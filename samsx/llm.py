"""LLM 调用封装：限速、重试、JSON 兜底、mock 模式。

为什么单独一层：
1. 批量跑 465 篇 × 多块，任何一处裸调 openai SDK 都会在限流时炸掉整批。
2. flash 模型偶尔仍会返回 ```json 包裹或前后带解释文字，必须剥离，
   否则一次解析失败就丢一个块，且失败原因不可见。
3. mock 模式让整条链路（切块→抽取→校验→入库）能在不烧钱的情况下回归测试。
"""

from __future__ import annotations

import json
import logging
import re
import threading
import time
import uuid
from dataclasses import dataclass

from . import config

log = logging.getLogger("samsx.llm")

_session_id = ""


def session_id() -> str:
    """OpenCode Go 网关要求每条请求带 x-opencode-session。

    一次 run 复用同一个 id：控制台里能把整批跑的用量归到一起，
    出问题时也能按 session 追溯。可用 SAMSX_SESSION_ID 显式指定。
    """
    global _session_id
    if not _session_id:
        _session_id = config.SESSION_ID or f"samsx-{uuid.uuid4().hex[:16]}"
    return _session_id


_clients: list = []          # 每个 key 一个 OpenAI client
_clients_lock = threading.Lock()
_throttle_lock = threading.Lock()
_last_call_by_key: dict[int, float] = {}   # key 序号 → 上次调用时间
_rr_counter = [0]                          # round-robin 计数器


def get_clients() -> list:
    """按 key 建 client 池。多线程安全。

    单 key 时返回长度 1 的列表，行为与旧版一致。
    """
    global _clients
    if _clients:
        return _clients
    with _clients_lock:
        if _clients:
            return _clients
        if config.MOCK:
            return []
        keys = config.api_keys()
        if not keys:
            raise RuntimeError(
                "未找到 API key。设置 SAMSX_API_KEYS（多 key 逗号分隔）"
                " 或其他：" + " / ".join(config.LLM_API_KEY_ENV)
            )
        from openai import OpenAI

        _clients = [OpenAI(api_key=k, base_url=config.LLM_BASE_URL) for k in keys]
        log.info("LLM: %s @ %s  keys=%d  session=%s",
                 config.LLM_MODEL, config.LLM_BASE_URL, len(_clients), session_id())
    return _clients


def get_client():
    """取单个 client（兼容旧调用方）。"""
    clients = get_clients()
    return clients[0] if clients else None


def _headers() -> dict:
    """Go 网关必需的路由头。Zen 端点会忽略它，所以无条件带上。"""
    return {"x-opencode-session": session_id()}


def _throttle(key_idx: int) -> None:
    """按 key 独立限速（线程安全）。

    ## 为什么必须按 key 分

    旧版用一个全局 `_last_call`，多线程下会互相覆盖、也不区分 key。
    改成 dict[key_idx] 后：每个 key 各自计算间隔，互不干扰；
    加锁只保护「读-算-写」这一段，sleep 放在锁外（不阻塞别的线程）。
    """
    global _last_call_by_key
    with _throttle_lock:
        last = _last_call_by_key.get(key_idx, 0.0)
        now = time.time()
        wait = config.REQUEST_INTERVAL - (now - last)
        if wait > 0:
            _last_call_by_key[key_idx] = now + wait
        else:
            _last_call_by_key[key_idx] = now
    if wait > 0:
        time.sleep(wait)


_JSON_FENCE = re.compile(r"```(?:json)?\s*(.*?)```", re.S)


def parse_json_loose(text: str):
    """尽最大努力从模型输出里抠出 JSON。

    顺序：直接解析 → 去代码栅栏 → 找第一个 { / [ 到最后一个 } / ]。
    全部失败返回 None（调用方据此记 fail 而不是崩溃）。
    """
    if not text:
        return None
    text = text.strip()

    for candidate in _candidates(text):
        try:
            return json.loads(candidate)
        except Exception:
            continue
    return None


def _candidates(text: str):
    yield text
    m = _JSON_FENCE.search(text)
    if m:
        yield m.group(1).strip()
    for open_ch, close_ch in (("{", "}"), ("[", "]")):
        s = text.find(open_ch)
        e = text.rfind(close_ch)
        if s != -1 and e > s:
            yield text[s : e + 1]


@dataclass
class LLMResult:
    ok: bool
    data: object = None
    raw: str = ""
    error: str = ""
    tokens: int = 0
    reasoning_tokens: int = 0
    finish_reason: str = ""
    seconds: float = 0.0


def _is_empty_content(raw: str, reasoning: str) -> bool:
    """判断这次调用是不是"被推理吃光了输出预算"。

    deepseek-v4.1-flash 是 reasoning 模型：reasoning_content 计入 completion_tokens。
    当 max_tokens 被推理耗尽时，content 会变成空字符串，而 finish_reason 仍报 "stop"
    —— 这是最阴的一种失败：不报错，只是什么都没返回。必须显式识别并重试。
    """
    return not raw.strip() and bool(reasoning and reasoning.strip())


def _reasoning_kwargs() -> dict:
    """推理开关参数。设为 "none" 时真正关掉推理（实测 5.4s → 3.6s）。

    为什么不传 None：OpenAI SDK 会把 None 序列化成 null 发出去，
    部分网关收到 null 会报参数错误。所以只在非空时才加这个键。
    """
    effort = getattr(config, "REASONING_EFFORT", "")
    if effort:
        return {"reasoning_effort": effort}
    return {}


# 单次调用允许的推理 token 上限。超过这个数的块，重试只会更浪费——
# 实测长表格块 reasoning 可吃 14000 token 而 content 仍为空，
# 提到 32000 也救不回来（只会再烧一次 14000+ token）。
# 判据：推理 token > 此值且 content 为空 → 直接放弃这个块，不重试。
REASONING_WASTE_TOKENS = int(
    __import__("os").environ.get("SAMSX_REASONING_WASTE", "6000"))


def call_json(
    system: str,
    user: str,
    *,
    model: str | None = None,
    max_tokens: int = 8000,
    temperature: float = 0.0,
    mock_payload=None,
) -> LLMResult:
    """发一次 JSON 模式调用。失败重试，最终失败返回 ok=False 而不是抛异常。

    多 key 时按 key 序号轮询分配（round-robin），每个 key 独立限速。
    """
    model = model or config.LLM_MODEL
    t0 = time.time()

    if config.MOCK:
        payload = mock_payload if mock_payload is not None else []
        return LLMResult(ok=True, data=payload, raw=json.dumps(payload, ensure_ascii=False),
                         seconds=time.time() - t0)

    clients = get_clients()
    if not clients:
        return LLMResult(ok=False, error="no_client")

    # round-robin 选 key：多线程下用计数器取模，天然分散
    with _throttle_lock:
        _rr_counter[0] = (_rr_counter[0] + 1) % (len(clients) * 1000)
        key_idx = _rr_counter[0] % len(clients)
    client = clients[key_idx]

    last_err = ""
    budget = max_tokens
    for attempt in range(1, config.MAX_RETRIES + 1):
        try:
            _throttle(key_idx)
            resp = client.chat.completions.create(
                model=model,
                messages=[
                    {"role": "system", "content": system},
                    {"role": "user", "content": user},
                ],
                temperature=temperature,
                max_tokens=budget,
                response_format={"type": "json_object"},
                extra_headers=_headers(),
                **_reasoning_kwargs(),
            )
            choice = resp.choices[0]
            msg = choice.message
            raw = msg.content or ""
            reasoning = getattr(msg, "reasoning_content", "") or ""
            usage = getattr(resp, "usage", None)
            toks = getattr(usage, "total_tokens", 0) if usage else 0
            details = getattr(usage, "completion_tokens_details", None) if usage else None
            rtoks = getattr(details, "reasoning_tokens", 0) if details else 0
            finish = choice.finish_reason or ""

            # 情况 1：推理吃光预算，content 为空
            if _is_empty_content(raw, reasoning):
                # 推理已经烧掉大量 token 还没出内容 —— 再重试只会再烧一次。
                # 这个块判为「不值得抽」，直接放弃，把预算留给别的块。
                if rtoks >= REASONING_WASTE_TOKENS:
                    last_err = (f"推理浪费 {rtoks} tok 仍无输出，放弃该块"
                                f"（阈值 {REASONING_WASTE_TOKENS}）")
                    log.warning("LLM 放弃块: %s", last_err)
                    return LLMResult(ok=False, error="reasoning_waste",
                                     tokens=toks, reasoning_tokens=rtoks,
                                     finish_reason=finish,
                                     seconds=time.time() - t0)
                budget = min(budget * 3, 32000)
                last_err = (f"推理耗尽输出预算 (reasoning={rtoks} tok)，"
                            f"content 为空；已提到 max_tokens={budget}")
                log.warning("LLM 空内容重试 (attempt %d/%d): %s",
                            attempt, config.MAX_RETRIES, last_err)
                time.sleep(config.RETRY_BACKOFF ** attempt)
                continue

            # 情况 2：真的返回了空（推理也没内容）→ 视为无数据
            if not raw.strip():
                return LLMResult(ok=False, error="empty_content", tokens=toks,
                                 reasoning_tokens=rtoks, finish_reason=finish,
                                 seconds=time.time() - t0)

            data = parse_json_loose(raw)
            if data is None:
                # JSON 解析失败最常见的原因是**被 max_tokens 截断**：
                # 模型返回了半个 JSON（如 {"devices":[{...},{... 突然结束）。
                # 实测在 full-budget 抽取长器件表时会发生，直接丢记录等于白花钱。
                # 判据：finish_reason=length 或内容明显不闭合 → 提高预算重试。
                truncated = (finish == "length"
                             or (raw.count("{") > raw.count("}")
                                 and raw.rstrip().endswith((",", ":", "[", "{")))
                             or (raw.count("[") > raw.count("]")))
                if truncated and budget < 32000 and attempt < config.MAX_RETRIES:
                    budget = min(budget * 2, 32000)
                    last_err = (f"JSON 被截断 (finish={finish}, {len(raw)} 字符)，"
                                f"已提到 max_tokens={budget}")
                    log.warning("LLM 截断重试 (attempt %d/%d): %s",
                                attempt, config.MAX_RETRIES, last_err)
                    time.sleep(config.RETRY_BACKOFF ** attempt)
                    continue
                last_err = f"JSON 解析失败 (attempt {attempt}): {raw[:200]}"
                log.warning(last_err)
                time.sleep(config.RETRY_BACKOFF ** attempt)
                continue
            return LLMResult(ok=True, data=data, raw=raw, tokens=toks,
                             reasoning_tokens=rtoks, finish_reason=finish,
                             seconds=time.time() - t0)
        except Exception as exc:  # noqa: BLE001 —— 限流/超时/网络都可能
            last_err = f"{type(exc).__name__}: {exc}"
            log.warning("LLM 调用失败 (attempt %d/%d): %s",
                        attempt, config.MAX_RETRIES, last_err)
            time.sleep(config.RETRY_BACKOFF ** attempt * 2)

    return LLMResult(ok=False, error=last_err, seconds=time.time() - t0)


def call_text(system: str, user: str, *, max_tokens: int = 4000) -> LLMResult:
    """非 JSON 场景（如二次清洗）留的口子。"""
    if config.MOCK:
        return LLMResult(ok=True, data="", raw="")
    clients = get_clients()
    if not clients:
        return LLMResult(ok=False, error="no_client")
    with _throttle_lock:
        _rr_counter[0] = (_rr_counter[0] + 1) % (len(clients) * 1000)
        key_idx = _rr_counter[0] % len(clients)
    client = clients[key_idx]
    try:
        _throttle(key_idx)
        resp = client.chat.completions.create(
            model=config.LLM_MODEL,
            messages=[
                {"role": "system", "content": system},
                {"role": "user", "content": user},
            ],
            max_tokens=max_tokens,
            extra_headers=_headers(),
            **_reasoning_kwargs(),
        )
        return LLMResult(ok=True, raw=resp.choices[0].message.content or "")
    except Exception as exc:  # noqa: BLE001
        return LLMResult(ok=False, error=f"{type(exc).__name__}: {exc}")

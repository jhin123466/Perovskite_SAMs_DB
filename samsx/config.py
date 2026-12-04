"""全局配置：路径、模型、阈值。

**所有路径只在这里出现一次**，其他模块一律 `from . import config` 取值，
不要再在各自模块里写 `Path(os.environ.get("SAMSX_DB", r"C:\\00_lym\\..."))`。

默认值全部相对**仓库根**，换机器只改环境变量、不改源码：
    SAMSX_ROOT              项目根（中间产物、canonical 库、论文清单的基准）
    SAMSX_AI_LAB_DATA       新语料根（paper_data）
    SAMSX_CORPUS            语料根（默认 = SAMSX_AI_LAB_DATA）
    SAMSX_LEGACY_MARKDOWN   旧语料根（SI 回挂来源）
    SAMSX_SI_SUPPLEMENT     手动补转的 SI 目录
    SAMSX_DB                抽取结果 / 知识图谱 / 分析产物根
    SAMSX_OUT               一次 run 的产物根（默认自动探测可写目录）
    SAMSX_RUN_LAYERS        annotate_devices 读的 _run_full/layers
    SAMSX_CANONICAL_XLSX    旧 canonical 分子库
    SAMSX_RESEARCH_LIST     论文清单 CSV
    SAMSX_JAVA / SAMSX_OPSIN_JAR   外部工具（OPSIN 需 JDK）

不想每次 export：把变量写进仓库根的 `.samsx.env`（每行 `KEY=value`，
已 gitignore），import samsx.config 时自动加载；模板见 `env.example`。
"""

from __future__ import annotations

import os
from dataclasses import dataclass, field
from pathlib import Path

# ── 仓库根 ────────────────────────────────────────────────
REPO_ROOT = Path(__file__).resolve().parent.parent


def _load_env_file(path: Path) -> None:
    """把 `KEY=value` 形式的环境变量文件灌进 os.environ（不覆盖已有值）。"""
    if not path.is_file():
        return
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        key, _, val = line.partition("=")
        os.environ.setdefault(key.strip(), val.strip().strip('"').strip("'"))


_load_env_file(REPO_ROOT / ".samsx.env")


def _env_path(name: str, default: Path) -> Path:
    v = os.environ.get(name, "").strip()
    return Path(v) if v else default


# ── 项目根：所有中间产物、语料、参考库的基准 ──────────────
PROJECT_ROOT = _env_path("SAMSX_ROOT", REPO_ROOT / "workdir")

# ── 输入语料 ──────────────────────────────────────────────
# 两套 MinerU 产物并存，布局完全不同（详见 corpus.py 顶部对照表）：
#   ① 新语料（2026-11-25 全量重转，MinerU 2.6.6 本地，liu/4090）
#      <DOI>/txt/<DOI>.md  + content_list.json + captions.json + images/
#      + figures/<DOI>/{fig_p###_##.png, manifest.json}   ← 组图 231 张
#      正文质量更好（-m txt 不丢字母），但**漏转了 SI**（442 行清单 0 个 _si.pdf）
#   ② 旧语料（2026-06 起，MinerU API）
#      <publisher>/<DOI>/{main.md, si*.md}
#      SI 齐全（300/441 篇，14.5MB），而 SI 装着 26.8% 的 PCE 数据
# ⇒ 默认组合：正文取新语料，SI 从旧语料按 paper_id 精确回挂。
AI_LAB_DATA = _env_path("SAMSX_AI_LAB_DATA", PROJECT_ROOT / "paper_data")

CORPUS_ROOT = _env_path("SAMSX_CORPUS", AI_LAB_DATA)

# ── 产物数据库根（sams_db：抽取结果 / 知识图谱 / 分析产物）──
# 后处理各阶段（build_master_table / build_kg_ready / analyze_kg / viz_kg …）
# 统一读这里；换机器只需 export SAMSX_DB=/new/path，不必改源码。
DB_ROOT = _env_path("SAMSX_DB", PROJECT_ROOT / "sams_db")
# 显式指定后端：paper_data | legacy | auto（默认按目录结构自动探测）
CORPUS_BACKEND = os.environ.get("SAMSX_CORPUS_BACKEND", "auto")
# 旧语料根：既是 legacy 后端的输入，也是新语料 SI 的回挂来源
LEGACY_MARKDOWN_ROOT = _env_path(
    "SAMSX_LEGACY_MARKDOWN", PROJECT_ROOT / "legacy_markdown")
# 兼容旧名：samsx 早期版本到处用 MARKDOWN_ROOT
MARKDOWN_ROOT = _env_path("SAMSX_MARKDOWN", CORPUS_ROOT)

# 组图根（新语料独有）
FIGURES_ROOT = CORPUS_ROOT / "figures"

# SI 补充目录：新语料漏转 SI，除从旧语料回挂外，还手动补转了一批
# （如 Wiley 的 SI 是 docx 格式，MinerU 转不了，用 python-docx 提取）。
# 结构：<paper_id>/si1.md，与旧语料一致，corpus.legacy_si_for 会自动合并两级来源。
SI_SUPPLEMENT_ROOT = _env_path(
    "SAMSX_SI_SUPPLEMENT", PROJECT_ROOT / "_scratch" / "si_supplement")

# ── 外部工具（OPSIN 是 Java 程序，需 JDK）─────────────────
JAVA_BIN = _env_path("SAMSX_JAVA", Path.home() / ".jdk" / "jdk-21" / "bin" / "java.exe")
OPSIN_JAR = _env_path("SAMSX_OPSIN_JAR", REPO_ROOT / "tools" / "opsin" / "opsin.jar")
# annotate_devices / fix_light_by_paper 读的那次全量 run 的 layers 目录
RUN_LAYERS_FULL = _env_path(
    "SAMSX_RUN_LAYERS", PROJECT_ROOT / "tmp" / "samsx_run" / "_run_full" / "layers")

# ── 产物根。默认写 tmp/，验证通过后再晋升正式目录 ──────────
# 注意：本机部分目录（tmp/data/docs/deliverables）常被 ACL/沙箱置为只读，
# 所以这里做**可写性探测**再决定落点，避免跑一半才炸。
_CANDIDATE_ROOTS = [
    PROJECT_ROOT / "tmp" / "samsx_run",
    PROJECT_ROOT / "_scratch" / "samsx_run",
    REPO_ROOT / "workdir" / "samsx_run",
]


def _first_writable(cands: list[Path]) -> Path:
    for c in cands:
        try:
            c.mkdir(parents=True, exist_ok=True)
            probe = c / ".write_probe"
            probe.write_text("ok", encoding="utf-8")
            probe.unlink()
            return c
        except Exception:  # noqa: BLE001
            continue
    # 全失败就用最后一处，让上层报明确错误
    return cands[-1]


OUTPUT_ROOT = _env_path("SAMSX_OUT", _first_writable(_CANDIDATE_ROOTS))

# ── 现有权威数据集（用于对齐字段 / 增量对比）──────────────
CANONICAL_XLSX = _env_path(
    "SAMSX_CANONICAL_XLSX",
    PROJECT_ROOT / "01_mol_extraction" / "batch_extraction_20250610" / "sams_canonical.xlsx")

# ── 论文清单（可选）：只抽清单内的论文 ─────────────────────
# 来自微信语料去重：443 篇纯 research（综述已单列）。
# 不设则抽 markdown 目录下全部（会混入综述，浪费 token 且拉低统计）。
RESEARCH_LIST_CSV = _env_path(
    "SAMSX_RESEARCH_LIST",
    PROJECT_ROOT / "tmp" / "2026-11-24_wechat_dedup" / "00_research_only.csv",
)
# ── LLM ──────────────────────────────────────────────────
# 走 OpenCode Go 的 OpenAI 兼容端点。
# ⚠️ 关键区别（踩过坑）：
#   Zen (pay-as-you-go)  https://opencode.ai/zen/v1
#   Go  (订阅制)         https://opencode.ai/zen/go/v1     ← 本项目用这个
# 两者 base URL 不同；用 Zen 端点调 Go 的 key 会报 402 Insufficient balance，
# 那其实是"路由错了"的伪装，不是真的没钱。
# Go 端点还强制要求 `x-opencode-session` 请求头，缺失会报 400 MissingSessionID。
LLM_BASE_URL = os.environ.get("SAMSX_BASE_URL", "https://opencode.ai/zen/go/v1")
LLM_MODEL = os.environ.get("SAMSX_MODEL", "deepseek-v4.1-flash")

# ── 关掉推理（实测提速 3 倍以上）────────────────────────────
# deepseek-v4.1-flash 默认是 reasoning 模型：每次调用先产出大量 reasoning_content，
# 计费且占输出预算。实测长块抽取时 reasoning 可吃 14000 token，把 content 挤成空串
# （finish_reason 仍报 stop，静默失败）。
#
# 实测五种关法（同一 prompt）：
#   baseline                    5.4s  reasoning=25
#   reasoning_effort="none"     3.6s  reasoning=0   ← 唯一真正有效且不慢的
#   reasoning_effort="minimal"  81.7s reasoning=21  ✗ 更慢
#   thinking={"type":"disabled"} 45.2s reasoning=0  ✗ 慢（网关不认这个键，走了别的分支）
#   enable_thinking=False       80.1s reasoning=18  ✗ 不认
#
# 设为 "none" 关闭；设 "" 或不设则用模型默认（带推理）。
# 抽取任务不需要推理——判定逻辑本来就交给代码，LLM 只抄原文。
REASONING_EFFORT = os.environ.get("SAMSX_REASONING", "none").strip()

# Go 用 OPENCODE_API_KEY（与 Zen 同一个变量名，靠 base URL 区分是哪个产品）
LLM_API_KEY_ENV = (
    "SAMSX_API_KEY",
    "OPENCODE_API_KEY",
    "OPENCODE_GO_API_KEY",
    "DEEPSEEK_API_KEY",
    "ANTHROPIC_API_KEY",
)

# 会话标识：Go 网关靠它做路由，必须每条请求带上。整个 run 复用同一个值，
# 便于在 OpenCode 控制台把一次批量跑的用量归到一起。
SESSION_ID = os.environ.get("SAMSX_SESSION_ID", "")

# 计价（USD / 1M tokens），用于跑完估算成本
PRICE_INPUT_PER_M = 0.30
PRICE_OUTPUT_PER_M = 1.20
PRICE_CACHE_READ_PER_M = 0.006

# 单次调用文本上限（flash 128K 上下文，留 ~8K 给输出）
MAX_CHARS_PER_CALL = int(os.environ.get("SAMSX_MAX_CHARS", "40000"))

REQUEST_INTERVAL = float(os.environ.get("SAMSX_INTERVAL", "1.0"))  # 秒/次
MAX_RETRIES = 3
RETRY_BACKOFF = 2.0

# mock 模式：不发网络请求，返回可预测的假数据，用于跑通链路
MOCK = os.environ.get("SAMSX_MOCK", "").lower() in {"1", "true", "yes"}


def api_key() -> str | None:
    """取单个 key（兼容旧调用方）。多 key 场景用 api_keys()。"""
    keys = api_keys()
    return keys[0] if keys else None


def api_keys() -> list[str]:
    """取全部可用 key（多 key 并发用）。

    ## 为什么要多 key

    实测单次 LLM 调用 10.6 秒、单篇约 111 次调用 → **单篇串行 20 分钟**，
    441 篇要 147 小时。而 OpenCode Go 单 key 的吞吐有上限（历史实测
    0.3–0.5 req/s 恒定，加并发只是在服务端排队），所以提速只能**多 key 并跑**。

    ## 怎么配多个

      SAMSX_API_KEYS=key1,key2,key3     ← 逗号分隔，优先级最高
      OPENCODE_API_KEY=key1             ← 单个 key 的旧写法，仍然兼容

    两个都设时以 SAMSX_API_KEYS 为准（不合并，避免重复 key 打两遍）。
    """
    multi = os.environ.get("SAMSX_API_KEYS", "").strip()
    if multi:
        keys = [k.strip() for k in multi.split(",") if k.strip()]
        if keys:
            return keys

    for name in LLM_API_KEY_ENV:
        v = os.environ.get(name)
        if v:
            return [v.strip()]
    return []


# ── 校验阈值 ──────────────────────────────────────────────
@dataclass(frozen=True)
class Ranges:
    """物理量合理区间。超界不丢数据，只打 flag 交人工。"""

    pce: tuple[float, float] = (0.0, 100.0)
    voc: tuple[float, float] = (0.0, 3.0)
    jsc: tuple[float, float] = (0.0, 60.0)
    ff: tuple[float, float] = (0.0, 100.0)
    molwt: tuple[float, float] = (50.0, 5000.0)
    homo: tuple[float, float] = (-10.0, -2.0)
    lumo: tuple[float, float] = (-6.0, 0.0)


RANGES = Ranges()

# PCE 与 Voc*Jsc*FF/100 的相对偏差容忍度
PCE_SELFCONSISTENCY_TOL = 0.15

# 证据回查：归一化后的模糊匹配下限
QUOTE_MATCH_MIN_RATIO = float(os.environ.get("SAMSX_QUOTE_RATIO", "0.90"))

# 分子去重时视为同一骨架的 InChIKey 前缀长度（第一段 = 14 字符）
IK_SKELETON_LEN = 14


# ── 锚定基团 SMARTS（沿用 01_mol_extraction/.../prep_candidates.py 口径）──
ANCHOR_SMARTS: dict[str, str] = {
    "phosphonic_acid": "[PX4](=O)([OX2H])([OX2H])",
    "carboxylic_acid": "[CX3](=O)[OX2H1]",
    "sulfonic_acid": "[SX4](=O)(=O)([OX2H])",
    "silane": "[Si]",
    "thiol": "[#6][SX2H]",
    "hydroxamic_acid": "[CX3](=O)[NX3H1]",
    "catechol": "c1cc(O)c(O)cc1",
    "boronic_acid": "[BX3]([OX2H])([OX2H])",
    "phosphoric_ester": "[PX4](=O)([OX2H0])",
}

# 骨架关键词 → 规范名（用于 Backbone_Primary 归并）
BACKBONE_KEYWORDS: dict[str, tuple[str, ...]] = {
    "carbazole": ("carbazol", "cz", "pac"),
    "triphenylamine": ("triphenylamin", "tpa", "tpat"),
    "phenothiazine": ("phenothiazin", "ptz"),
    "phenoxazine": ("phenoxazin", "pox"),
    "spirobifluorene": ("spiro", "bifluoren"),
    "fluorene": ("fluoren",),
    "thiophene": ("thiophen", "tt", "bdt"),
    "triarylamine": ("triarylamin", "tpa"),
    "fullerene": ("c60", "c70", "pcbm", "icba", "fulleren"),
}

# 首轮粗筛关键词：正文里出现才算候选篇
SAM_KEYWORDS = (
    "self-assembled monolayer",
    "self assembled monolayer",
    "SAM",
    "SAMs",
    "anchoring group",
    "phosphonic acid",
    "carbazole",
    "PACz",
    "PAcz",
    "2PACz",
    "Me-4PACz",
    "4PADCB",
    "hole-transport layer",
    "hole transport layer",
    "HTL",
)

# 章节切分用的标题词（MinerU 输出的 markdown 标题层级不完整，兜底用行内黑体/编号）
SECTION_HINTS = (
    "abstract",
    "introduction",
    "result",
    "discussion",
    "method",
    "experimental",
    "conclusion",
    "reference",
    "acknowledg",
    "associated content",
    "author information",
    "supporting information",
    "supplementary",
    "synthesis",
    "device fabrication",
    "characterization",
    "materials and methods",
    "methods",
    "experimental section",
    "experimental methods",
    "device preparation",
    "film preparation",
    "table",
    "figure",
)


@dataclass
class RunPaths:
    """一次运行的目录布局。"""

    root: Path = field(default_factory=lambda: OUTPUT_ROOT)

    @property
    def layers(self) -> Path:
        return self.root / "layers"

    @property
    def jsonl(self) -> Path:
        return self.root / "jsonl"

    @property
    def logs(self) -> Path:
        return self.root / "logs"

    @property
    def reports(self) -> Path:
        return self.root / "reports"

    def ensure(self) -> "RunPaths":
        for p in (self.root, self.layers, self.jsonl, self.logs, self.reports):
            p.mkdir(parents=True, exist_ok=True)
        return self


def run_paths(subdir: str | None = None) -> RunPaths:
    root = OUTPUT_ROOT if not subdir else OUTPUT_ROOT / subdir
    return RunPaths(root=root).ensure()

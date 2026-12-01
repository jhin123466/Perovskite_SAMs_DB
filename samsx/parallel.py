"""论文级并发抽取：把「一篇一篇跑」改成「N 篇同时跑」。

## 为什么必须并发

实测单次 LLM 调用 **10.6 秒**，单篇约 111 次调用（60 块路由 + 约 50 次抽取）
→ 单篇串行 **约 20 分钟**。441 篇就是 147 小时（6 天），完全不可行。

## 并发的两层

1. **论文级**：N 个 worker 线程，每个处理一篇。这是主要提速手段
   （论文之间完全独立，没有共享状态）。
2. **key 级**：`llm.py` 内部 round-robin 把请求分给多个 key，
   每个 key 独立限速。两个 key 时理论上 2× 吞吐。

## 线程安全的关键点

- **写盘**：所有 JSONL 追加都加锁，且保持「每篇落一次盘」的粒度
  （中断最多丢一篇，不会丢整批）
- **进度计数**：用锁保护
- **LLM client**：`get_clients()` 内部有锁，线程安全
- **切块**：纯 CPU、无共享状态，可以放心并行

## 为什么不按块并发

按块并发看似更细，但同一篇论文的块共享 `src_text`（证据回查用），
且抽取结果要按篇聚合。按篇切分边界最清晰，出错时也容易定位。
"""

from __future__ import annotations

import logging
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed

from . import build, config, extract, segment, validate

log = logging.getLogger("samsx.parallel")


class _Sink:
    """线程安全的产物累加器。

    ## 为什么每篇立即落盘

    全量跑 147 小时（串行）或十几小时（并发），中途断掉不能全丢。
    每篇完成后把当前全量写一遍（JSONL 覆盖写），中断后 `--resume` 能接上。

    ## 为什么加锁

    多线程同时 `extend` 列表再写盘会互相覆盖、写出半行 JSON。
    锁保护的是「追加 + 写盘」这个整体，不是每个小操作。
    """

    def __init__(self, rp):
        self.rp = rp
        self.lock = threading.Lock()
        self.mol_raw: list = []
        self.devices: list = []
        self.evidence: list = []
        self.tables: list = []
        self.n_done = 0
        self.n_failed = 0
        self.errors: list[tuple[str, str]] = []

        # 断点续跑：先读已有产物
        self.mol_raw = build.read_jsonl(rp.jsonl / "L2_mol_raw.jsonl")
        self.devices = build.read_jsonl(rp.jsonl / "L3_devices_raw.jsonl")
        self.evidence = build.read_jsonl(rp.jsonl / "L1_evidence.jsonl")
        self.tables = build.read_jsonl(rp.jsonl / "L1_tables.jsonl")

    def done_papers(self) -> set[str]:
        return {r.get("paper_id") for r in self.mol_raw if r.get("paper_id")}

    def add_paper(self, paper, chunks, mols, devs) -> None:
        """登记一篇的产物并立即落盘。"""
        with self.lock:
            self.evidence.extend(c.to_dict() for c in chunks)
            for c in chunks:
                self.tables.extend(segment.table_to_rows(c))
            self.mol_raw.extend(mols)
            self.devices.extend(devs)
            self.n_done += 1

            build.write_jsonl(self.rp.jsonl / "L2_mol_raw.jsonl", self.mol_raw)
            build.write_jsonl(self.rp.jsonl / "L3_devices_raw.jsonl", self.devices)
            build.write_jsonl(self.rp.jsonl / "L1_evidence.jsonl", self.evidence)
            build.write_jsonl(self.rp.jsonl / "L1_tables.jsonl", self.tables)

    def add_failure(self, paper_id: str, err: str) -> None:
        with self.lock:
            self.n_failed += 1
            self.errors.append((paper_id, err))

    def snapshot(self) -> dict:
        with self.lock:
            return {
                "molecules": len(self.mol_raw),
                "devices": len(self.devices),
                "evidence": len(self.evidence),
                "tables": len(self.tables),
                "done": self.n_done,
                "failed": self.n_failed,
                "errors": list(self.errors),
            }


def _process_one(paper, *, budget: int, chunk_chars: int) -> dict:
    """处理一篇论文：切块 → 抽取 → 校验。纯函数式，无共享状态。

    返回 {paper_id, chunks, molecules, devices, routed, errors}
    任何异常都在这里兜住，不往上抛（一篇失败不能拖垮整批）。
    """
    t0 = time.time()
    try:
        chunks = segment.segment_paper(paper, max_chars=chunk_chars)
        if not chunks:
            return {"paper_id": paper.paper_id, "chunks": [], "molecules": [],
                    "devices": [], "routed": 0, "errors": ["无内容"], "seconds": 0}

        res = extract.extract_paper(paper, chunks, budget_chunks=budget)

        # 证据回查 + 结构重算（与串行版完全一致，不能改动口径）
        src_text = _paper_text(paper)
        for i, m in enumerate(res.molecules):
            ok, ratio = validate.verify_quote(m.get("evidence_quote"), src_text)
            m["quote_verified"] = ok
            m["quote_ratio"] = ratio
            m["doi"] = paper.doi
            facts = validate.compute_structure(m.get("smiles_raw"))
            m["smiles_canonical"] = facts.smiles_canonical
            m["inchi_key"] = facts.inchi_key
            m["ik_skeleton"] = facts.ik_skeleton
            m["structure"] = facts.to_dict()
            if facts.parse_error:
                m["structure_error"] = facts.parse_error
            res.molecules[i] = m

        for i, d in enumerate(res.devices):
            ok, ratio = validate.verify_quote(d.get("evidence_quote"), src_text)
            d["quote_verified"] = ok
            d["quote_ratio"] = ratio
            d["doi"] = paper.doi
            d = validate.normalize_device(d)
            chk = validate.check_device(d.get("pce"), d.get("voc"), d.get("jsc"),
                                        d.get("ff"), d.get("area"))
            d["flags"] = chk.flags
            d["pce_computed"] = chk.pce_computed
            d["pce_deviation"] = chk.pce_deviation
            d["device_ok"] = chk.ok
            res.devices[i] = d

        return {
            "paper_id": paper.paper_id,
            "chunks": chunks,
            "molecules": res.molecules,
            "devices": res.devices,
            "routed": res.routed,
            "errors": res.errors,
            "seconds": time.time() - t0,
        }
    except Exception as exc:  # noqa: BLE001
        log.exception("抽取失败 %s", paper.paper_id)
        return {"paper_id": paper.paper_id, "chunks": [], "molecules": [],
                "devices": [], "routed": 0,
                "errors": [f"{type(exc).__name__}: {exc}"], "seconds": time.time() - t0}


def _paper_text(paper) -> str:
    """证据回查用的全文（正文 + SI）。必须与 cli._paper_text 一致。"""
    from pathlib import Path

    parts = []
    if paper.main_path:
        parts.append(Path(paper.main_path).read_text(encoding="utf-8", errors="ignore"))
    for sp in paper.si_paths:
        parts.append(Path(sp).read_text(encoding="utf-8", errors="ignore"))
    return "\n".join(parts)


def run_parallel(papers: list, rp, *, workers: int = 4, budget: int = 60,
                 chunk_chars: int = 4000, resume: bool = False) -> dict:
    """并发跑一批论文。返回汇总统计。

    workers 建议 = key 数量 × 2 ~ key 数量 × 4。
    key 本身有吞吐上限，worker 太多只是排队；但留些余量能掩盖网络抖动。
    """
    sink = _Sink(rp)

    if resume:
        done = sink.done_papers()
        if done:
            before = len(papers)
            papers = [p for p in papers if p.paper_id not in done]
            log.info("[resume] 已完成 %d 篇，跳过；剩余 %d 篇",
                     before - len(papers), len(papers))

    if not papers:
        print("[parallel] 没有待处理论文")
        return sink.snapshot()

    total = len(papers)
    print(f"[parallel] {total} 篇 | workers={workers} | budget={budget}")
    t0 = time.time()

    with ThreadPoolExecutor(max_workers=workers) as pool:
        futures = {
            pool.submit(_process_one, p, budget=budget, chunk_chars=chunk_chars): p
            for p in papers
        }
        for i, fut in enumerate(as_completed(futures), 1):
            paper = futures[fut]
            try:
                r = fut.result()
            except Exception as exc:  # noqa: BLE001
                sink.add_failure(paper.paper_id, f"{type(exc).__name__}: {exc}")
                continue

            if r["errors"] and not r["chunks"]:
                sink.add_failure(r["paper_id"], "; ".join(r["errors"])[:200])
            else:
                sink.add_paper(paper, r["chunks"], r["molecules"], r["devices"])

            elapsed = time.time() - t0
            eta = (elapsed / i) * (total - i) if i else 0
            print(f"[{i}/{total}] {r['paper_id'][:44]:46s} "
                  f"块{len(r['chunks']):3d} 路由{r['routed']:2d} "
                  f"分子{len(r['molecules']):3d} 器件{len(r['devices']):3d} "
                  f"{r['seconds']:5.1f}s  ETA {eta/60:5.1f}min"
                  + (f"  err:{len(r['errors'])}" if r["errors"] else ""))

    stats = sink.snapshot()
    stats["seconds"] = time.time() - t0
    print(f"\n[parallel] 完成 {stats['done']} 篇，失败 {stats['failed']} 篇，"
          f"用时 {stats['seconds']/60:.1f} 分钟")
    print(f"[parallel] 分子原始 {stats['molecules']} 条 / 器件 {stats['devices']} 条 / "
          f"证据块 {stats['evidence']} / 表格行 {stats['tables']}")
    if stats["errors"]:
        print(f"[parallel] 失败样例: {stats['errors'][:3]}")
    return stats

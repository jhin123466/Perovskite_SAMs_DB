"""CLI：分阶段可重跑，每阶段产物落盘，支持断点续跑与小样本试跑。

典型用法:
    # 0. 建清单（不花钱）
    python -m samsx.cli scan --limit 5

    # 1. 切块 + 路由 + 抽取（花钱，先 3 篇验证）
    python -m samsx.cli extract --limit 3

    # 2. 只做归并与建库（不花钱，可反复调）
    python -m samsx.cli build

    # 3. 一键全流程
    python -m samsx.cli run --limit 3

    # mock 全链路自检（不花钱、不联网）
    set SAMSX_MOCK=1 && python -m samsx.cli run --limit 2
"""

from __future__ import annotations

import argparse
import importlib
import json
import logging
import sys
import time
from pathlib import Path

from . import (build, components as components_mod, config, contlist,
               corpus, devices as devices_mod, extract, molfigure, parallel,
               reconcile, segment, validate)

# 后处理阶段（cli 子命令名 → 模块 → 说明），顺序即依赖顺序。
# `python -m samsx.cli post` 按这个顺序全跑一遍；单个阶段也可单独跑。
POST_STAGES = [
    ("annotate", "samsx.annotate_devices", "标注光照条件 + 标记列错位/异常值"),
    ("fix-light", "samsx.fix_light_by_paper", "按论文整体修正漏标的光照条件"),
    ("fill-smiles", "samsx.fill_smiles", "① 旧 canonical 库名字精确匹配补 SMILES"),
    ("opsin", "samsx.opsin_iupac", "② OPSIN 解析 IUPAC 全名（需 JDK + opsin.jar）"),
    ("merge", "samsx.merge_by_inchikey", "按 InChIKey 归并同一结构的多种写法"),
    ("master", "samsx.build_master_table", "★ 生成全量主表 SAMs_master.xlsx"),
    ("kg", "samsx.build_kg_ready", "知识图谱节点/边 + graph.graphml"),
    ("analyze", "samsx.analyze_kg", "连通性 / 中心性 / Louvain 社区"),
    ("viz", "samsx.viz_kg", "可视化：静态 PNG+PDF / ECharts / pyvis"),
    ("gephi", "samsx.gephi", "Gephi 导出：GEXF + 三个 CSV 导入包"),
]
STAGE_MODULES = {name: module for name, module, _ in POST_STAGES}


def _setup_logging(run_paths, verbose: bool) -> None:
    level = logging.DEBUG if verbose else logging.INFO
    fmt = "%(asctime)s [%(levelname)s] %(name)s: %(message)s"
    handlers = [logging.StreamHandler(sys.stdout),
                logging.FileHandler(run_paths.logs / "samsx.log", encoding="utf-8")]
    logging.basicConfig(level=level, format=fmt, handlers=handlers, force=True)


def cmd_scan(args) -> int:
    rp = config.run_paths(args.out)
    _setup_logging(rp, args.verbose)

    allowed = None if getattr(args, "all_papers", False) else segment.load_research_list()
    backend = getattr(args, "corpus_backend", None)
    # root 传 None，让 corpus 按 backend 自己选根（legacy → 旧 markdown）
    papers = corpus.discover_papers(
        None, limit=args.limit, allowed=allowed, backend=backend)
    rows = [p.to_dict() for p in papers]
    n = build.write_jsonl(rp.jsonl / "L1_corpus.jsonl", rows)

    with_main = sum(1 for p in papers if p.has_main)
    with_si = sum(1 for p in papers if p.si_paths)
    with_doi = sum(1 for p in papers if p.doi)
    hits = sorted(papers, key=lambda p: -p.sam_keyword_hits)
    main_chars = sum(p.n_main_chars for p in papers)
    si_chars = sum(p.n_si_chars for p in papers)

    scope = "清单内纯 research" if allowed else "全部（含综述）"
    shown_root = (config.LEGACY_MARKDOWN_ROOT if backend == "legacy"
                  else config.CORPUS_ROOT)
    shown_layout = "legacy" if backend == "legacy" else corpus.detect_layout(config.CORPUS_ROOT)
    print(f"[L1] 语料根: {shown_root}（布局={shown_layout}）")
    print(f"[L1] 范围: {scope}")
    print(f"[L1] 论文 {n} 篇 | 有 main {with_main} | 有 SI {with_si} | 有 DOI {with_doi}")
    print(f"[L1] 正文 {main_chars/1e6:.1f} MB | SI {si_chars/1e6:.1f} MB"
          f"（SI 来自旧语料回挂）")
    print(f"[L1] SAM 关键词命中 Top 10:")
    for p in hits[:10]:
        print(f"     {p.sam_keyword_hits:5d}  {p.paper_id[:60]}  ({p.year or '?'})")
    print(f"[L1] 产物: {rp.jsonl / 'L1_corpus.jsonl'}")
    return 0


def cmd_extract(args) -> int:
    rp = config.run_paths(args.out)
    _setup_logging(rp, args.verbose)

    if not config.MOCK and not config.api_key():
        print("ERROR: 未找到 API key。设置 SAMSX_API_KEYS（多 key 逗号分隔）"
              " 或 " + " / ".join(config.LLM_API_KEY_ENV), file=sys.stderr)
        print("       或先用 SAMSX_MOCK=1 跑通链路。", file=sys.stderr)
        return 2

    papers = _load_or_scan(rp, args.limit, getattr(args, "paper", None),
                           getattr(args, "all_papers", False))

    # ── 并发路径（默认）：论文级线程池 + 多 key 轮询 ──
    workers = getattr(args, "workers", 0) or 1
    if workers > 1 or getattr(args, "parallel", False):
        nkeys = len(config.api_keys()) if not config.MOCK else 0
        if nkeys and workers == 1:
            # 没显式给 --workers 但配了多 key 时，默认按 key 数 × 2 起
            workers = max(2, nkeys * 2)
        print(f"[extract] 并发模式 workers={workers} keys={nkeys}")
        stats = parallel.run_parallel(
            papers, rp, workers=workers, budget=args.budget,
            chunk_chars=args.chunk_chars, resume=args.resume)
        _finish_extract(rp, args, stats)
        return 0

    # 断点续跑：已完成 paper_id 跳过
    done = set()
    if args.resume:
        for r in build.read_jsonl(rp.jsonl / "L2_mol_raw.jsonl"):
            done.add(r.get("paper_id"))
        for r in build.read_jsonl(rp.jsonl / "L1_tables.jsonl"):
            done.add(r.get("paper_id"))
        if done:
            print(f"[resume] 已完成 {len(done)} 篇，跳过")

    mol_raw_path = rp.jsonl / "L2_mol_raw.jsonl"
    dev_raw_path = rp.jsonl / "L3_devices_raw.jsonl"
    ev_path = rp.jsonl / "L1_evidence.jsonl"
    tb_path = rp.jsonl / "L1_tables.jsonl"

    mol_raw = build.read_jsonl(mol_raw_path) if args.resume else []
    devices = build.read_jsonl(dev_raw_path) if args.resume else []
    evidence = build.read_jsonl(ev_path) if args.resume else []
    tables = build.read_jsonl(tb_path) if args.resume else []

    t0 = time.time()
    n_done = 0
    for paper in papers:
        if paper.paper_id in done:
            continue

        chunks = segment.segment_paper(paper, max_chars=args.chunk_chars)
        if not chunks:
            print(f"[skip] {paper.paper_id} 无内容")
            continue

        # L1 / L2 落盘（这两层不花钱）
        evidence.extend(c.to_dict() for c in chunks)
        for c in chunks:
            tables.extend(segment.table_to_rows(c))

        # L3 / L4 抽取
        res = extract.extract_paper(paper, chunks, budget_chunks=args.budget)

        # 立即做证据回查与结构重算，脏数据当场标，不留到后面
        # 注意：normalize_device 返回新 dict，必须**写回列表**，
        # 否则 FF 换算、flags 全部丢掉（曾因此丢 device_ok 字段）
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

        mol_raw.extend(res.molecules)
        devices.extend(res.devices)
        n_done += 1

        print(f"[{n_done}/{len(papers)-len(done)}] {paper.paper_id[:50]:52s} "
              f"块{len(chunks):3d} 路由{res.routed:2d} 分子{len(res.molecules):2d} "
              f"器件{len(res.devices):3d}" + (f"  err:{len(res.errors)}" if res.errors else ""))

        # 每篇立即落盘，中断不丢
        build.write_jsonl(mol_raw_path, mol_raw)
        build.write_jsonl(dev_raw_path, devices)
        build.write_jsonl(ev_path, evidence)
        build.write_jsonl(tb_path, tables)

    # 无新论文时也确保空文件存在，供 build 阶段读取
    for p, rows in ((mol_raw_path, mol_raw), (dev_raw_path, devices),
                    (ev_path, evidence), (tb_path, tables)):
        if not p.exists():
            build.write_jsonl(p, rows)

    dt = time.time() - t0
    print(f"\n[extract] 新处理 {n_done} 篇，用时 {dt:.1f}s")
    print(f"[extract] 累计: 分子原始 {len(mol_raw)} 条 / 器件 {len(devices)} 条 / "
          f"证据块 {len(evidence)} / 表格行 {len(tables)}")
    print(f"[extract] 产物目录: {rp.root}")
    return 0


def _finish_extract(rp, args, stats: dict) -> None:
    """extract 的收尾输出（并发/串行共用）。"""
    print(f"[extract] 产物目录: {rp.root}")
    if stats.get("errors"):
        print(f"[extract] ⚠️ {len(stats['errors'])} 篇失败，可用 --resume 重跑")


def cmd_build(args) -> int:
    rp = config.run_paths(args.out)
    _setup_logging(rp, args.verbose)

    mol_raw = build.read_jsonl(rp.jsonl / "L2_mol_raw.jsonl")
    devices_raw = build.read_jsonl(rp.jsonl / "L3_devices_raw.jsonl")
    if not mol_raw and not devices_raw:
        print("ERROR: 没有抽取结果，先跑 extract", file=sys.stderr)
        return 2

    # ── 证据闸门：quote 没通过的不进库 ──
    if not args.keep_unverified:
        n0, n1 = len(mol_raw), len(devices_raw)
        mol_raw = [m for m in mol_raw if m.get("quote_verified")]
        devices_raw = [d for d in devices_raw if d.get("quote_verified")]
        print(f"[gate] 证据回查：分子 {n0}→{len(mol_raw)}，器件 {n1}→{len(devices_raw)}")

    # ── L2 分子：归并 ──
    molecules = reconcile.reconcile_molecules(mol_raw)
    build.write_jsonl(rp.jsonl / "L2_molecules.jsonl", [m.to_dict() for m in molecules])

    # ── ★ 统一去重：L3/L4/L5 必须基于**同一个列表**生成 device_id ──
    # 曾经踩的坑：build_device_records 内部自己 dedupe，用去重后下标；
    # 而 build_component_links / build_composites 用原始列表下标 →
    # 同一器件得到不同 ID，L4/L5 与 L3 的 device_id 交集为 0。
    # 修法：在 build 阶段统一去重一次，后面全用这个列表。
    devices_deduped, n_merged = devices_mod.dedupe_devices(devices_raw)
    print(f"[dedupe] 器件 {len(devices_raw)} → {len(devices_deduped)}"
          f"（合并 {len(n_merged)} 条）")

    # ── L3 器件：器件记录本身（不含分子归属）──
    dev_records = devices_mod.build_device_records(devices_deduped, skip_dedupe=True)
    build.write_jsonl(rp.jsonl / "L3_devices.jsonl",
                      [r.to_dict() for r in dev_records])

    # ── L4 成分关联：器件 × 分子 多对多（role 住这里）──
    components, unresolved = components_mod.build_component_links(
        devices_deduped, molecules)
    build.write_jsonl(rp.jsonl / "L4_components.jsonl",
                      [c.to_dict() for c in components])
    build.write_jsonl(rp.jsonl / "L5_unresolved.jsonl", unresolved)

    # ── L5 聚合：全部可重算，不存原始事实 ──
    summaries = components_mod.build_molecule_summaries(
        devices_deduped, components, molecules)
    composites = components_mod.build_composites(devices_deduped, components)
    components_mod.attach_member_names(composites, molecules)

    # 每个器件含哪些分子（供对照分析用）
    dev_molecules: dict[str, list[str]] = {}
    for c in components:
        if c.molecule_key:
            dev_molecules.setdefault(c.device_id, []).append(c.molecule_key)

    # 回填器件的复合标记
    for r in dev_records:
        mols = dev_molecules.get(r.device_id) or []
        r.n_components = len(mols)
        r.is_composite = len(mols) > 1

    contrasts = devices_mod.find_contrasts(
        dev_records, device_molecules=dev_molecules)

    build.write_jsonl(rp.jsonl / "L5_mol_summary.jsonl",
                      [s.to_dict() for s in summaries])
    build.write_jsonl(rp.jsonl / "L5_composites.jsonl",
                      [g.to_dict() for g in composites])
    build.write_jsonl(rp.jsonl / "L5_contrasts.jsonl",
                      [c.to_dict() for c in contrasts])

    # 重写 L3（is_composite 已回填）
    build.write_jsonl(rp.jsonl / "L3_devices.jsonl",
                      [r.to_dict() for r in dev_records])

    lq = components_mod.link_quality(components, unresolved)
    dc = devices_mod.device_coverage(dev_records)

    stats = {
        "n_papers": len({d.get("paper_id") for d in devices_raw} |
                        {m.get("paper_id") for m in mol_raw}),
        "n_chunks": len(build.read_jsonl(rp.jsonl / "L1_evidence.jsonl")),
        "n_mol_raw": len(mol_raw),
        "link_quality": lq,
        "device_coverage": dc,
    }

    db = build.build_duckdb(rp)
    xlsx = build.write_excel(
        rp, molecules, dev_records,
        components=components, summaries=summaries,
        composites=composites, contrasts=contrasts, unresolved=unresolved,
    )
    rep = build.write_report(rp, stats, molecules, dev_records,
                             components, summaries, composites,
                             contrasts, unresolved)

    drep = None
    if not args.no_diff:
        try:
            from . import diff as diff_mod

            d = diff_mod.diff_against_canonical(molecules)
            drep = diff_mod.write_diff_report(rp, d)
        except Exception as exc:  # noqa: BLE001
            log.warning("对账失败: %s", exc)

    n_composite = sum(1 for r in dev_records if r.is_composite)
    print(f"[L2] 唯一分子 {len(molecules)} 个（原始记录 {len(mol_raw)} 条）")
    print(f"[L3] 器件 {len(dev_records)} 条，复合器件 {n_composite} 条")
    print(f"[L4] 成分关联 {len(components)} 行，连上 {lq['n_linked']} "
          f"({lq['link_rate']*100:.0f}%)，未连 {lq['n_unresolved']}"
          + (f"，兜底猜 {lq['n_fuzzy']}" if lq['n_fuzzy'] else ""))
    print(f"[L5] 分子摘要 {len(summaries)} 个｜复合体系 "
          f"{sum(1 for g in composites if g.is_composite)} 组｜"
          f"条件对照 {len(contrasts)} 对")
    print(f"[db] {db or '(未生成)'}")
    print(f"[xlsx] {xlsx}")
    print(f"[report] {rep}")
    if drep:
        print(f"[diff] {drep}")
    return 0


def cmd_run(args) -> int:
    rc = cmd_scan(args)
    if rc:
        return rc
    rc = cmd_extract(args)
    if rc:
        return rc
    return cmd_build(args)


def cmd_stats(args) -> int:
    """快速看某一层，不写代码。"""
    rp = config.run_paths(args.out)
    fname = build.LAYER_TABLES.get(args.layer)
    if not fname:
        print(f"未知层 {args.layer}，可选: {', '.join(build.LAYER_TABLES)}", file=sys.stderr)
        return 2
    rows = build.read_jsonl(rp.jsonl / fname)
    print(f"[{args.layer}] {len(rows)} 行")
    if rows:
        keys = list(rows[0].keys())
        print(f"字段({len(keys)}): {', '.join(keys)}")
        for r in rows[: args.n]:
            brief = {k: (str(r[k])[:60] if r.get(k) is not None else None) for k in keys[:8]}
            print("  ", json.dumps(brief, ensure_ascii=False))
    return 0


# ── helpers ──────────────────────────────────────────────

def cmd_figures(args) -> int:
    """建立「分子 → 结构图」索引。

    为什么不花钱：MinerU 转换时已经把结构图裁出来、并给每个图块打了
    `<summary>chemical</summary>` 标签 + 一句文本描述（常含分子名）。
    本命令只做三件事的对接：分子名（L2） ↔ 图块描述 ↔ 图片文件。
    纯文本匹配 + 文件存在性检查，不调用任何 API。
    """
    rp = config.run_paths(args.out)
    _setup_logging(rp, args.verbose)

    # 分子来源：优先用已建好的 L2，否则从 canonical 读
    molecules: list = []
    l2 = build.read_jsonl(rp.jsonl / "L2_molecules.jsonl")
    if l2:
        molecules = [_dict_to_molecule(d) for d in l2]
        print(f"[fig] 从 L2_molecules 读入 {len(molecules)} 个分子")
    else:
        try:
            from . import diff as diff_mod

            canon = diff_mod.load_canonical()
            molecules = [_canonical_to_molecule(c) for c in canon]
            print(f"[fig] L2 不存在，从 canonical 读入 {len(molecules)} 个分子")
        except Exception as exc:  # noqa: BLE001
            print(f"ERROR: 没有分子来源（L2 或 canonical）: {exc}", file=sys.stderr)
            return 2

    if not molecules:
        print("ERROR: 分子列表为空", file=sys.stderr)
        return 2

    # 扫描论文的结构图
    allowed = None if args.all_papers else segment.load_research_list()
    backend = getattr(args, "corpus_backend", None)
    papers = corpus.discover_papers(
        None, allowed=allowed, limit=args.limit, backend=backend)

    # 图来源按语料布局分派：
    #   paper_data → figindex（组图 manifest 优先，回落 content_list 面板）
    #   legacy     → molfigure（读 markdown 里的 <summary>chemical</summary>）
    layout = corpus.detect_layout(config.CORPUS_ROOT)
    use_figindex = (backend == "paper_data") or (backend is None and layout == "paper_data")

    figures_by_paper: dict[str, list] = {}
    n_papers_with_figs = 0
    if use_figindex:
        from . import figindex

        figures_by_paper = figindex.scan_all(
            [p.paper_id for p in papers], config.CORPUS_ROOT,
            prefer_groups=not args.flat)
        n_papers_with_figs = len(figures_by_paper)
        print(f"[fig] 后端: figindex（组图 manifest 优先 + content_list 回落）")
    else:
        for p in papers:
            figs: list = []
            if p.main_path:
                figs += molfigure.extract_chemical_figures(p.paper_id, Path(p.main_path))
            for sp in p.si_paths:
                figs += molfigure.extract_chemical_figures(p.paper_id, Path(sp))
            if figs:
                figures_by_paper[p.paper_id] = figs
                n_papers_with_figs += 1
        print(f"[fig] 后端: molfigure（旧 markdown <summary> 标签）")

    total_figs = sum(len(v) for v in figures_by_paper.values())
    exists_figs = sum(1 for v in figures_by_paper.values() for f in v if f.exists)
    print(f"[fig] 扫描 {len(papers)} 篇 → {n_papers_with_figs} 篇有 chemical 图块，"
          f"共 {total_figs} 张（其中 {exists_figs} 张图片文件真实存在）")

    # 建「论文 → 分子」索引（用于 paper_fallback）
    papers_with_molecules: dict[str, list] = {}
    for m in molecules:
        for doc in (m.dois or []):
            papers_with_molecules.setdefault(str(doc), []).append(m)

    # 只要纯二维骨架结构式（排除轨道图/ESP/3D/超胞/器件/合成/表征/性能）
    want = () if args.any_type else tuple(args.types.split(","))
    links, stats = molfigure.link_figures_to_molecules(
        molecules, figures_by_paper,
        papers_with_molecules=papers_with_molecules,
        want_types=want,
        use_image_check=not args.no_image_check,
    )
    build.write_jsonl(rp.jsonl / "L1_mol_figures.jsonl",
                      [l.to_dict() for l in links])

    # 导出高置信图片
    exported = 0
    if args.export:
        out_dir = rp.root / "figures"
        exported = molfigure.export_figures(
            links, out_dir, min_confidence=args.min_confidence,
            split_layout=not args.flat)
        print(f"[fig] 导出 {exported} 张图 → {out_dir}")

    print(f"[fig] 匹配 {len(links)} 条，覆盖分子 "
          f"{stats['n_linked_molecules']}/{stats['n_molecules']} "
          f"({stats['link_rate']*100:.0f}%)")
    print(f"[fig] 匹配方式: {stats['by_method']}")
    print(f"[fig] 图类型: {stats.get('by_figure_type', {})}"
          f"（被排除的图块 {stats.get('n_rejected', 0)} 张）")
    print(f"[fig] 版式: {stats.get('by_layout', {})}"
          f"（multi = 多分子并排，补 SMILES 需先切分）")
    print(f"[fig] 产物: {rp.jsonl / 'L1_mol_figures.jsonl'}")
    return 0


def _dict_to_molecule(d: dict):
    """从 JSONL 字典还原 MergedMolecule（只填图匹配要用的字段）。"""
    return reconcile.MergedMolecule(
        molecule_key=d.get("molecule_key") or "",
        name_primary=d.get("name_primary") or "",
        names_all=list(d.get("names_all") or []),
        dois=list(d.get("dois") or []),
    )


def _canonical_to_molecule(c: dict):
    """canonical 行 → MergedMolecule（最小字段）。"""
    name = c.get("name") or ""
    key = c.get("inchi_key") or reconcile.normalize_name(name)
    doi = c.get("doi")
    return reconcile.MergedMolecule(
        molecule_key=key or name,
        name_primary=name,
        names_all=[name] if name else [],
        dois=[str(doi)] if doi else [],
    )


def _load_or_scan(rp, limit, paper_filter: str | None = None,
                  all_papers: bool = False, corpus_backend: str | None = None):
    rows = build.read_jsonl(rp.jsonl / "L1_corpus.jsonl")
    if rows:
        papers = [_dict_to_paper(r) for r in rows]
    else:
        allowed = None if all_papers else segment.load_research_list()
        papers = corpus.discover_papers(
            None, limit=limit, allowed=allowed, backend=corpus_backend)
        build.write_jsonl(rp.jsonl / "L1_corpus.jsonl", [p.to_dict() for p in papers])
    if paper_filter:
        # 子串匹配 paper_id，便于只跑某几篇做验证
        papers = [p for p in papers if paper_filter in p.paper_id]
    if limit:
        papers = papers[:limit]
    return papers


def _dict_to_paper(d: dict) -> segment.Paper:
    return segment.Paper(**{k: d.get(k) for k in segment.Paper.__dataclass_fields__})


def _paper_text(paper) -> str:
    parts = []
    if paper.main_path:
        parts.append(Path(paper.main_path).read_text(encoding="utf-8", errors="ignore"))
    for sp in paper.si_paths:
        parts.append(Path(sp).read_text(encoding="utf-8", errors="ignore"))
    return "\n".join(parts)


# ── 参数 ─────────────────────────────────────────────────

def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="samsx", description="多尺度 SAM 文献抽取工具链")
    p.add_argument("--verbose", action="store_true", help="DEBUG 日志")
    sub = p.add_subparsers(dest="cmd", required=True)

    def common(sp):
        sp.add_argument("--out", default=None, help="运行子目录名（默认直接用 OUTPUT_ROOT）")
        sp.add_argument("--limit", type=int, default=None, help="只跑前 N 篇")
        sp.add_argument("--paper", default=None,
                        help="按 paper_id 子串只跑指定论文，如 --paper adu3493")
        sp.add_argument("--budget", type=int, default=60, help="单篇最多送多少个证据块给 LLM")
        sp.add_argument("--chunk-chars", type=int, default=4000, help="证据块目标字符数")
        sp.add_argument("--resume", action="store_true", help="断点续跑，跳过已完成论文")
        sp.add_argument("--keep-unverified", action="store_true",
                        help="不丢弃证据回查失败的记录")
        sp.add_argument("--no-diff", action="store_true",
                        help="跳过与 sams_canonical.xlsx 的对账")
        sp.add_argument("--all-papers", action="store_true",
                        help="忽略论文清单，抽全部（含综述）")
        sp.add_argument("--corpus-backend", default=None,
                        choices=["paper_data", "legacy", "auto"],
                        help="语料布局：paper_data=新语料(AI_lab), legacy=旧 markdown, "
                             "auto=按目录结构自动探测（默认）")
        sp.add_argument("--workers", type=int, default=0,
                        help="并发 worker 数（论文级）。0=自动（有 key 时按 key 数×2，"
                             "否则 1=串行）")
        sp.add_argument("--parallel", action="store_true",
                        help="强制并发模式（即使 --workers 没显式给）")
        sp.add_argument("--verbose", action="store_true", help="DEBUG 日志")

    for name, fn, desc in (
        ("scan", cmd_scan, "只建 L0 论文清单（不花钱）"),
        ("extract", cmd_extract, "切块 + 路由 + LLM 抽取（花钱）"),
        ("build", cmd_build, "归并 + 建库（不花钱）"),
        ("run", cmd_run, "scan + extract + build"),
        ("stats", cmd_stats, "查看某一层"),
        ("figures", cmd_figures, "建分子→结构图索引（不花钱）"),
    ):
        sp = sub.add_parser(name, help=desc)
        common(sp)
        if name == "stats":
            sp.add_argument("layer", choices=list(build.LAYER_TABLES))
            sp.add_argument("-n", type=int, default=5)
        if name == "figures":
            sp.add_argument("--export", action="store_true",
                            help="把高置信图片复制到 <out>/figures/")
            sp.add_argument("--min-confidence", type=float, default=0.6,
                            help="导出时的最低置信度（默认 0.6）")
            sp.add_argument("--types", default="good",
                            help="保留哪类图，逗号分隔：good/suspect（默认 good="
                                 "仅纯二维骨架结构式）")
            sp.add_argument("--any-type", action="store_true",
                            help="不按图类型过滤（会混入轨道图/ESP/器件图等）")
            sp.add_argument("--no-image-check", action="store_true",
                            help="跳过图像特征兜底检查")
            sp.add_argument("--flat", action="store_true",
                            help="导出时不按 single/multi 分目录；"
                                 "配 paper_data 后端时表示「不用组图、看 content_list 面板」")

    # ── 后处理阶段：全部不花钱，产物落 SAMSX_DB ──────────────
    for name, module, desc in POST_STAGES:
        sp = sub.add_parser(name, help=desc)
        sp.add_argument("--verbose", action="store_true", help="DEBUG 日志")
        if module in ("samsx.viz_kg", "samsx.gephi"):
            sp.add_argument("--only", default="all",
                            choices=(["static", "interactive", "pyvis", "all"]
                                     if module.endswith("viz_kg")
                                     else ["gexf", "packs", "all"]),
                            help="只出其中一种产物（默认全出）")
            sp.add_argument("--kg", type=Path, default=None,
                            help="节点/边 CSV 目录（默认 $SAMSX_DB/05_kg）")
            sp.add_argument("--analysis", type=Path, default=None,
                            help="analyze_kg 产物目录（默认 $SAMSX_DB/06_analysis）")
            sp.add_argument("--out", type=Path, default=None, help="输出目录")

    sp = sub.add_parser("post", help="按顺序跑完全部后处理阶段（不花钱）")
    sp.add_argument("--skip", default="",
                    help="跳过哪些阶段，逗号分隔，如 --skip opsin,viz,gephi")
    sp.add_argument("--verbose", action="store_true", help="DEBUG 日志")
    return p


def _run_stage(args, module: str) -> int:
    """把 cli 子命令转给对应模块的 main()。"""
    mod = importlib.import_module(module)
    if module in ("samsx.viz_kg", "samsx.gephi"):
        argv = ["--only", args.only]
        for flag in ("kg", "analysis", "out"):
            val = getattr(args, flag, None)
            if val is not None:
                argv += [f"--{flag}", str(val)]
        return mod.main(argv)
    return mod.main()


def cmd_post(args) -> int:
    skip = {s.strip() for s in args.skip.split(",") if s.strip()}
    unknown = skip - {name for name, _, _ in POST_STAGES}
    if unknown:
        print(f"未知阶段: {sorted(unknown)}；可选: "
              f"{[n for n, _, _ in POST_STAGES]}")
        return 2
    for name, module, desc in POST_STAGES:
        if name in skip:
            print(f"\n=== 跳过 {name}（{desc}）===")
            continue
        print(f"\n=== {name}：{desc} ===")
        rc = _run_stage(args, module)
        if rc:
            print(f"阶段 {name} 返回 {rc}，中止")
            return rc
    return 0


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    if args.cmd == "post":
        return cmd_post(args)
    if args.cmd in STAGE_MODULES:
        return _run_stage(args, STAGE_MODULES[args.cmd])
    handlers = {"scan": cmd_scan, "extract": cmd_extract, "build": cmd_build,
                "run": cmd_run, "stats": cmd_stats, "figures": cmd_figures}
    return handlers[args.cmd](args)


if __name__ == "__main__":
    raise SystemExit(main())

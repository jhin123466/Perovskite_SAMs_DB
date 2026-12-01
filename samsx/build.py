"""多尺度数据库构建：五层结构与查询产物。

层结构（v2，替代原六层）:
    L1 语料   L1_corpus / L1_evidence / L1_tables      不可变基础事实
    L2 分子   L2_mol_raw / L2_molecules                化学实体（有 InChIKey）
    L3 器件   L3_devices                               实验观测，不知道自己的分子
    L4 成分   L4_components                            器件 × 分子 多对多（role 住这里）
    L5 聚合   L5_mol_summary / L5_composites / L5_contrasts   派生，可随时重算

关键原则：**L5 不存原始事实**，全部可从 L2+L3+L4 重算。改归并规则不必重抽。

产物：
    jsonl/*.jsonl                各层 JSONL（原始真相）
    layers/samsx.sqlite          SQL 查询层（DuckDB 不可用时自动降级）
    layers/sams_molecules.xlsx   对外交付（molecules / devices / components /
                                 mol_summary / composites / contrasts）
    reports/*.md                 审计 + 对账
"""

from __future__ import annotations

import json
import logging
import re
from pathlib import Path

from . import config
from .components import ComponentLink, CompositeGroup, MoleculeDeviceSummary
from .devices import ContrastPair, DeviceRecord
from .reconcile import MergedMolecule

log = logging.getLogger("samsx.build")


# ═══════════════════════════════════════════════════════════
# JSONL 读写
# ═══════════════════════════════════════════════════════════

def write_jsonl(path: Path, rows: list[dict]) -> int:
    path.parent.mkdir(parents=True, exist_ok=True)
    n = 0
    with path.open("w", encoding="utf-8") as f:
        for r in rows:
            f.write(json.dumps(r, ensure_ascii=False, default=str) + "\n")
            n += 1
    return n


def read_jsonl(path: Path) -> list[dict]:
    if not path.exists():
        return []
    out = []
    with path.open("r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if line:
                try:
                    out.append(json.loads(line))
                except json.JSONDecodeError:
                    continue
    return out


# ═══════════════════════════════════════════════════════════
# DuckDB 层
# ═══════════════════════════════════════════════════════════

LAYER_TABLES = {
    "L1_corpus": "L1_corpus.jsonl",
    "L1_evidence": "L1_evidence.jsonl",
    "L1_tables": "L1_tables.jsonl",
    "L2_mol_raw": "L2_mol_raw.jsonl",
    "L2_molecules": "L2_molecules.jsonl",
    "L3_devices": "L3_devices.jsonl",
    "L4_components": "L4_components.jsonl",
    "L5_mol_summary": "L5_mol_summary.jsonl",
    "L5_composites": "L5_composites.jsonl",
    "L5_contrasts": "L5_contrasts.jsonl",
    "L5_unresolved": "L5_unresolved.jsonl",
}


def build_duckdb(run_paths, db_path: Path | None = None) -> Path | None:
    """把 JSONL 挂成 DuckDB 视图。DuckDB 缺失时自动降级 SQLite。"""
    try:
        import duckdb
    except ImportError:
        log.warning("duckdb 未安装，降级到 SQLite（功能等价，性能略低）")
        return build_sqlite(run_paths)

    db_path = db_path or (run_paths.layers / "samsx.duckdb")
    db_path.parent.mkdir(parents=True, exist_ok=True)
    if db_path.exists():
        db_path.unlink()

    con = duckdb.connect(str(db_path))
    created = []
    try:
        for table, fname in LAYER_TABLES.items():
            p = run_paths.jsonl / fname
            if not p.exists():
                continue
            con.execute(
                f"CREATE OR REPLACE TABLE {table} AS "
                f"SELECT * FROM read_json_auto('{p.as_posix()}')"
            )
            created.append(table)

        # 便利视图：分子 × 器件 的扁平连接
        if {"L3_molecules", "L4_devices", "L5_stacks"} <= set(created):
            con.execute(
                """
                CREATE OR REPLACE VIEW v_mol_device AS
                SELECT
                    m.molecule_key, m.name_primary, m.smiles_canonical, m.inchi_key,
                    m.backbone, m.anchor, m.n_papers, m.best_confidence,
                    d.paper_id, d.pce, d.voc, d.jsc, d.ff,
                    d.stack_text, d.pvsk_comp,
                    s.link_method, s.link_confidence
                FROM L5_stacks s
                JOIN L3_molecules m ON m.molecule_key = s.molecule_key
                JOIN L4_devices d ON CAST(d.rowid AS VARCHAR) IS NOT NULL
                WHERE s.molecule_key IS NOT NULL
                """
            )
        # 覆盖度视图
        if "L3_molecules" in created:
            con.execute(
                """
                CREATE OR REPLACE VIEW v_mol_quality AS
                SELECT
                    *,
                    CASE
                      WHEN inchi_key IS NOT NULL THEN 'A_has_structure'
                      WHEN smiles_canonical IS NOT NULL THEN 'B_smiles_no_inchikey'
                      ELSE 'C_name_only'
                    END AS quality_tier
                FROM L3_molecules
                """
            )
        con.close()
    except Exception as exc:  # noqa: BLE001
        log.warning("DuckDB 构建失败(%s)，降级 SQLite", exc)
        try:
            con.close()
        except Exception:  # noqa: BLE001
            pass
        return build_sqlite(run_paths)

    log.info("DuckDB 已构建: %s (%d 表)", db_path, len(created))
    return db_path


def build_sqlite(run_paths, db_path: Path | None = None) -> Path:
    """零依赖后备：把各层 JSONL 灌进 SQLite。

    DuckDB 缺失或装不上时用这条路径保证"库"这个交付物一定存在。
    列类型全部按 TEXT/REAL 宽松存，查询照样能 WHERE/JOIN，只是没有列式加速。
    465 篇的规模下差别可以忽略。
    """
    import json as _json
    import sqlite3

    db_path = db_path or (run_paths.layers / "samsx.sqlite")
    db_path.parent.mkdir(parents=True, exist_ok=True)
    if db_path.exists():
        db_path.unlink()

    con = sqlite3.connect(str(db_path))
    created = []
    try:
        for table, fname in LAYER_TABLES.items():
            rows = read_jsonl(run_paths.jsonl / fname)
            if not rows:
                continue
            # 收集全部键（JSONL 各行列可能不同）
            cols: list[str] = []
            seen = set()
            for r in rows:
                for k in r:
                    if k not in seen:
                        seen.add(k)
                        cols.append(k)
            col_defs = ", ".join(f'"{c}"' for c in cols)
            con.execute(f'CREATE TABLE "{table}" ({col_defs})')
            placeholders = ", ".join("?" for _ in cols)

            def val(v):
                if isinstance(v, (dict, list)):
                    return _json.dumps(v, ensure_ascii=False)
                if isinstance(v, bool):
                    return int(v)
                return v

            con.executemany(
                f'INSERT INTO "{table}" VALUES ({placeholders})',
                [tuple(val(r.get(c)) for c in cols) for r in rows],
            )
            created.append(table)
        con.commit()
    finally:
        con.close()

    log.info("SQLite 已构建: %s (%d 表)", db_path, len(created))
    return db_path



# ═══════════════════════════════════════════════════════════
# Excel 交付表
# ═══════════════════════════════════════════════════════════

MOL_COLUMNS = [
    "molecule_key", "name_primary", "names_all", "smiles_canonical", "inchi_key",
    "ik_skeleton", "formula", "molwt_avg", "molwt_exact", "heavy_atoms",
    "rings", "aromatic_rings", "aliphatic_rings", "hbd", "hba",
    "rotatable_bonds", "tpsa", "logp", "fraction_csp3", "formal_charge",
    "anchor", "backbone", "roles_seen", "n_mentions", "n_papers", "dois",
    "best_confidence", "status", "smiles_disagreement", "conflicts",
    # L5 聚合摘要：这个分子挂了多少器件
    "n_devices", "n_as_main", "n_as_co_adsorbent", "n_composite_devices",
    "dev_pce_best", "dev_pce_median", "dev_pce_spread",
]

DEV_COLUMNS = [
    "device_id", "paper_id", "doi", "condition_label",
    "pce", "voc", "jsc", "ff", "area", "area_bin",
    "stack_text", "stack_sig", "arch", "pvsk_comp",
    "annealing_temp_c", "solvent", "concentration_mM", "interface_role",
    "is_best", "is_average", "n_components", "is_composite",
    "evidence_line_start", "evidence_line_end", "quote_verified",
    "confidence", "flags",
]

COMP_COLUMNS = [
    "device_id", "paper_id", "molecule_key", "molecule_name_raw",
    "role", "ratio", "is_primary", "link_method", "link_confidence", "notes",
]


# Excel/openpyxl 不允许的字符：C0 控制符（\x00-\x1f，除 \t\n\r）。
# 这些是 PDF 转文字时带进正文的残留（实测 "ptz\x00cpa"、"MeO\x00 2PACz" 这种），
# 一旦落到 xlsx 单元格，openpyxl 抛 IllegalCharacterError，整本 xlsx 写不出来
# —— 全量跑 6 小时后才发现，只能降级 CSV。必须在写盘前清洗。
_ILLEGAL_XL = re.compile(r"[\x00-\x08\x0b\x0c\x0e-\x1f]")


def _clean_cell(v):
    """递归清洗单元格值里的非法控制字符。"""
    if isinstance(v, str):
        return _ILLEGAL_XL.sub(" ", v)
    if isinstance(v, list):
        return [_clean_cell(x) for x in v]
    if isinstance(v, tuple):
        return tuple(_clean_cell(x) for x in v)
    if isinstance(v, dict):
        return {_clean_cell(k) if isinstance(k, str) else k: _clean_cell(x)
                for k, x in v.items()}
    return v


def _clean_rows(rows: list[dict]) -> list[dict]:
    return [{k: _clean_cell(v) for k, v in r.items()} for r in rows]


def write_excel(
    run_paths,
    molecules: list[MergedMolecule],
    devices: list[DeviceRecord],
    components: list[ComponentLink] | None = None,
    summaries: list[MoleculeDeviceSummary] | None = None,
    composites: list[CompositeGroup] | None = None,
    contrasts: list[ContrastPair] | None = None,
    unresolved: list[dict] | None = None,
) -> Path:
    """产交付 xlsx。失败时降级为 csv（openpyxl 缺失也不至于没产物）。

    sheets:
      molecules     唯一分子 + 结构字段 + 器件聚合摘要
      devices       器件（PCE 等），不含分子归属
      components    ★ 器件×分子 关联（role/ratio 在这里）
      mol_summary   每个分子参与多少器件（含作为共吸附剂）
      composites    复合体系分组
      contrasts     条件对照对
      unresolved    未连上分子的成分
    """
    out = run_paths.layers / "sams_molecules.xlsx"
    summary_index = {s.molecule_key: s for s in (summaries or [])}

    mol_rows = []
    for m in molecules:
        st = m.structure or {}
        s = summary_index.get(m.molecule_key)
        mol_rows.append({
            "molecule_key": m.molecule_key,
            "name_primary": m.name_primary,
            "names_all": " | ".join(m.names_all),
            "smiles_canonical": m.smiles_canonical,
            "inchi_key": m.inchi_key,
            "ik_skeleton": m.ik_skeleton,
            "formula": st.get("formula"),
            "molwt_avg": st.get("molwt_avg"),
            "molwt_exact": st.get("molwt_exact"),
            "heavy_atoms": st.get("heavy_atoms"),
            "rings": st.get("rings"),
            "aromatic_rings": st.get("aromatic_rings"),
            "aliphatic_rings": st.get("aliphatic_rings"),
            "hbd": st.get("hbd"),
            "hba": st.get("hba"),
            "rotatable_bonds": st.get("rotatable_bonds"),
            "tpsa": st.get("tpsa"),
            "logp": st.get("logp"),
            "fraction_csp3": st.get("fraction_csp3"),
            "formal_charge": st.get("formal_charge"),
            "anchor": m.anchor,
            "backbone": m.backbone,
            "roles_seen": json.dumps(m.roles, ensure_ascii=False),
            "n_mentions": m.n_mentions,
            "n_papers": m.n_papers,
            "dois": " | ".join(m.dois),
            "best_confidence": m.best_confidence,
            "status": m.status,
            "smiles_disagreement": m.smiles_disagreement,
            "conflicts": " | ".join(m.conflicts),
            "n_devices": s.n_devices if s else 0,
            "n_as_main": s.n_as_main if s else 0,
            "n_as_co_adsorbent": s.n_as_co_adsorbent if s else 0,
            "n_composite_devices": s.n_composite_devices if s else 0,
            "dev_pce_best": s.pce_best if s else None,
            "dev_pce_median": s.pce_median if s else None,
            "dev_pce_spread": s.pce_spread if s else None,
        })

    dev_rows = [{c: getattr(d, c, None) for c in DEV_COLUMNS} for d in devices]
    for r, d in zip(dev_rows, devices):
        r["flags"] = " | ".join(d.flags)

    comp_rows = []
    for c in (components or []):
        row = c.to_dict()
        row["notes"] = " | ".join(c.notes)
        comp_rows.append({k: row.get(k) for k in COMP_COLUMNS})

    summary_rows = [s.to_dict() for s in (summaries or [])]
    composite_rows = [g.to_dict() for g in (composites or [])]
    contrast_rows = [c.to_dict() for c in (contrasts or [])]

    # 写盘前统一清洗非法控制字符（PDF 转文字残留，见 _ILLEGAL_XL 注释）
    mol_rows = _clean_rows(mol_rows)
    dev_rows = _clean_rows(dev_rows)
    comp_rows = _clean_rows(comp_rows)
    summary_rows = _clean_rows(summary_rows)
    composite_rows = _clean_rows(composite_rows)
    contrast_rows = _clean_rows(contrast_rows)
    if unresolved:
        unresolved = _clean_rows(unresolved)

    try:
        import pandas as pd

        with pd.ExcelWriter(out, engine="openpyxl") as xw:
            pd.DataFrame(mol_rows, columns=MOL_COLUMNS).to_excel(
                xw, sheet_name="molecules", index=False)
            pd.DataFrame(dev_rows, columns=DEV_COLUMNS).to_excel(
                xw, sheet_name="devices", index=False)
            if comp_rows:
                pd.DataFrame(comp_rows, columns=COMP_COLUMNS).to_excel(
                    xw, sheet_name="components", index=False)
            if summary_rows:
                pd.DataFrame(summary_rows).to_excel(
                    xw, sheet_name="mol_summary", index=False)
            if composite_rows:
                pd.DataFrame(composite_rows).to_excel(
                    xw, sheet_name="composites", index=False)
            if contrast_rows:
                pd.DataFrame(contrast_rows).to_excel(
                    xw, sheet_name="contrasts", index=False)
            if unresolved:
                pd.DataFrame(unresolved).to_excel(
                    xw, sheet_name="unresolved", index=False)
        return out
    except Exception as exc:  # noqa: BLE001
        log.warning("Excel 写入失败(%s)，降级为 CSV", exc)
        import pandas as pd

        base = out.with_suffix("")
        pd.DataFrame(mol_rows, columns=MOL_COLUMNS).to_csv(
            f"{base}.molecules.csv", index=False, encoding="utf-8-sig")
        pd.DataFrame(dev_rows, columns=DEV_COLUMNS).to_csv(
            f"{base}.devices.csv", index=False, encoding="utf-8-sig")
        if comp_rows:
            pd.DataFrame(comp_rows, columns=COMP_COLUMNS).to_csv(
                f"{base}.components.csv", index=False, encoding="utf-8-sig")
        return Path(f"{base}.molecules.csv")


# ═══════════════════════════════════════════════════════════
# 审计报告
# ═══════════════════════════════════════════════════════════

def write_report(
    run_paths,
    stats: dict,
    molecules: list[MergedMolecule],
    devices: list["DeviceRecord"],
    components: list["ComponentLink"],
    summaries: list["MoleculeDeviceSummary"],
    composites: list["CompositeGroup"],
    contrasts: list["ContrastPair"],
    unresolved: list[dict],
) -> Path:
    """审计报告。读者是"决定这批数据能不能用"的人，所以只放能改决策的东西。"""
    out = run_paths.reports / "audit.md"

    tier = {"A_has_structure": 0, "B_smiles_no_inchikey": 0, "C_name_only": 0}
    for m in molecules:
        if m.inchi_key:
            tier["A_has_structure"] += 1
        elif m.smiles_canonical:
            tier["B_smiles_no_inchikey"] += 1
        else:
            tier["C_name_only"] += 1

    verified = sum(1 for d in devices if d.quote_verified)
    inconsistent = sum(
        1 for d in devices
        if any(str(f).startswith("pce_inconsistent") for f in d.flags)
    )
    composite_devs = [d for d in devices if d.is_composite]
    multi_mol = [s for s in summaries if s.n_devices >= 2]
    composites_real = [g for g in composites if g.is_composite]

    lq = stats.get("link_quality") or {}
    by_role = lq.get("by_role") or {}
    by_method = lq.get("by_method") or {}

    lines = [
        "# samsx 抽取审计报告",
        "",
        f"- schema: {__import__('samsx').SCHEMA_VERSION}",
        f"- 模型: {config.LLM_MODEL} @ {config.LLM_BASE_URL}",
        f"- 语料: {stats.get('n_papers', 0)} 篇 / {stats.get('n_chunks', 0)} 证据块",
        f"- 分子: 唯一 {len(molecules)} 个，原始记录 {stats.get('n_mol_raw', 0)} 条",
        f"- 器件: {len(devices)} 条，其中**复合器件 {len(composite_devs)} 条**",
        f"- 成分关联: {len(components)} 行",
        "",
        "## 分子质量分层",
        "",
        "| 层 | 数量 | 占比 | 含义 |",
        "|---|---|---|---|",
    ]
    total = max(len(molecules), 1)
    meaning = {
        "A_has_structure": "有 InChIKey，结构可信",
        "B_smiles_no_inchikey": "有 SMILES 但算不出 InChIKey",
        "C_name_only": "只有名字，需补 SMILES",
    }
    for k, v in tier.items():
        lines.append(f"| {k} | {v} | {v/total*100:.1f}% | {meaning[k]} |")

    lines += [
        "",
        "## 器件证据校验",
        "",
        f"- 引用回查通过: {verified}/{len(devices)} "
        f"({verified/max(len(devices),1)*100:.1f}%)",
        f"- PCE 自洽性异常: {inconsistent}",
        "",
        "## 成分关联（L4）★ 复合 SAM 的核心",
        "",
        f"- 成分行数: {lq.get('n_components', 0)}",
        f"- 已连到分子: {lq.get('n_linked', 0)} "
        f"({lq.get('link_rate', 0)*100:.1f}%)",
        f"- 未连上: {lq.get('n_unresolved', 0)}"
        f"（明细见 unresolved sheet）",
        f"- **其中按同篇唯一候选兜底猜的: {lq.get('n_fuzzy', 0)}**"
        f"（置信 0.4，需抽查）",
        "",
        "| 角色 | 数量 | 含义 |",
        "|---|---|---|",
    ]
    role_meaning = {
        "main_SAM": "主 SAM",
        "co_adsorbent": "共吸附剂（SAM 溶液里，自带锚定基团）",
        "additive": "前驱液添加剂",
        "interlayer": "独立夹层（PVK/PTAA 等）",
        "passivation": "表面钝化剂",
        "unknown": "角色未识别",
    }
    for r in ("main_SAM", "co_adsorbent", "additive", "interlayer",
              "passivation", "unknown"):
        n = by_role.get(r, 0)
        if n:
            lines.append(f"| {r} | {n} | {role_meaning[r]} |")

    lines += ["", "| 连接方式 | 数量 |", "|---|---|"]
    for k, v in sorted(by_method.items(), key=lambda kv: -kv[1]):
        lines.append(f"| {k} | {v} |")

    lines += [
        "",
        "## 复合体系（L5）",
        "",
        f"- 复合体系组数: {len(composites_real)}",
        f"- 复合器件数: {len(composite_devs)}",
        f"- 单分子体系组数: {len(composites) - len(composites_real)}",
        "",
        "> 复合体不是分子（无 InChIKey），只作为分组存在，不参与结构计算。",
    ]
    if composites_real:
        lines += ["", "### 复合体系 Top 20", "",
                  "| 组成 | 器件数 | PCE最好 | PCE中位 | 论文数 |",
                  "|---|---|---|---|---|"]
        for g in sorted(composites_real, key=lambda x: -x.n_devices)[:20]:
            lines.append(
                f"| {' + '.join(g.member_names or g.members)} | {g.n_devices} | "
                f"{g.pce_best} | {g.pce_median} | {len(g.papers)} |"
            )

    lines += [
        "",
        "## 分子侧器件覆盖",
        "",
        f"- 有器件的分子: {len(summaries)}",
        f"- 多器件分子（≥2）: {len(multi_mol)}",
        f"- 作为共吸附剂出现过的分子: "
        f"{sum(1 for s in summaries if s.n_as_co_adsorbent)}",
        "",
        "> 「作为共吸附剂出现过」= 这个分子参与过复合体系器件。",
        "> 这是旧设计拿不到的：那时 co-adsorbent 只记在 role 文本里，没有器件数据。",
    ]
    if multi_mol:
        lines += ["", "### 多器件分子 Top 30", "",
                  "| 分子 | 器件数 | 主SAM | 共吸附 | 复合器件 | PCE最好 | PCE中位 | 跨度 |",
                  "|---|---|---|---|---|---|---|---|"]
        for s in sorted(multi_mol, key=lambda x: -x.n_devices)[:30]:
            lines.append(
                f"| {s.molecule_name} | {s.n_devices} | {s.n_as_main} | "
                f"{s.n_as_co_adsorbent} | {s.n_composite_devices} | "
                f"{s.pce_best} | {s.pce_median} | {s.pce_spread} |"
            )

    if contrasts:
        lines += ["", f"## 条件对照 Top 20（同篇、共享分子、PCE 差异最大）", "",
                  "| 共享分子 | 论文 | PCE高 | PCE低 | 差 | 差异维度 |",
                  "|---|---|---|---|---|---|"]
        for c in contrasts[:20]:
            lines.append(
                f"| {', '.join(c.shared_molecules) or '-'} | "
                f"{c.paper_id[:32]} | {c.pce_hi} | {c.pce_lo} | "
                f"{c.delta} | {c.note} |"
            )

    problem = [m for m in molecules if m.smiles_disagreement or m.conflicts]
    if problem:
        lines += ["", "## 需人工复核（SMILES 冲突）", ""]
        for m in problem[:40]:
            lines.append(f"- **{m.name_primary}** ({m.n_papers} 篇) — {m.status}")
            for c in m.conflicts[:4]:
                lines.append(f"  - {c}")

    name_only = [m for m in molecules if not m.inchi_key and not m.smiles_canonical]
    if name_only:
        lines += ["", f"## 仅名字无结构（{len(name_only)} 个，需补 SMILES）", ""]
        for m in name_only[:40]:
            lines.append(f"- {m.name_primary} — {m.n_papers} 篇，骨架={m.backbone}")
        if len(name_only) > 40:
            lines.append(f"- ... 另有 {len(name_only)-40} 个")

    if unresolved:
        lines += ["", f"## 未连上分子的成分（{len(unresolved)} 条，需人工看）", ""]
        for u in unresolved[:30]:
            lines.append(
                f"- {u.get('molecule_name_raw') or '(无成分)'} "
                f"[{u.get('reason')}] paper={str(u.get('paper_id'))[:28]} "
                f"PCE={u.get('pce')}"
            )

    out.write_text("\n".join(lines), encoding="utf-8")
    return out

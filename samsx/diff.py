"""与现有 sams_canonical.xlsx 对账：算清"这次多抓到了什么、有没有抓错"。

为什么需要这一层：
新 pipeline 如果只产出一个漂亮的新表，无法判断它比旧表好还是坏。
对账给出三个可核验的数字：
  1. overlap      —— 两边都有的分子（验证新流程没把老数据丢掉）
  2. new          —— 只有新表有的（增量价值）
  3. dropped      —— 只有旧表有的（潜在回退，必须逐条看）

对比键优先用 InChIKey（结构层面可比），退化用归一化名字。
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from pathlib import Path

from . import config
from .reconcile import MergedMolecule, normalize_name

log = logging.getLogger("samsx.diff")


@dataclass
class DiffResult:
    matched: list[tuple] = field(default_factory=list)      # (new_name, old_name, key, how)
    new_only: list[str] = field(default_factory=list)
    old_only: list[str] = field(default_factory=list)
    field_mismatch: list[dict] = field(default_factory=list)
    n_new: int = 0
    n_old: int = 0
    matched_by: dict[str, int] = field(default_factory=dict)

    def to_dict(self) -> dict:
        return {
            "n_new": self.n_new,
            "n_old": self.n_old,
            "n_matched": len(self.matched),
            "n_new_only": len(self.new_only),
            "n_old_only": len(self.old_only),
            "matched_by": self.matched_by,
            "new_only": self.new_only[:200],
            "old_only": self.old_only[:200],
            "field_mismatch": self.field_mismatch[:100],
        }


def load_canonical(path: Path | None = None) -> list[dict]:
    """读旧 canonical 表。列名按已知 schema 取，缺列自动跳过。"""
    path = path or config.CANONICAL_XLSX
    if not path.exists():
        log.warning("canonical 表不存在: %s", path)
        return []
    try:
        import openpyxl
    except ImportError:
        log.warning("openpyxl 缺失，跳对账")
        return []

    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    ws = wb.active
    rows = ws.iter_rows(values_only=True)
    header = [str(h) if h is not None else "" for h in next(rows)]
    out = []
    for r in rows:
        if not any(c is not None for c in r):
            continue
        d = dict(zip(header, r))
        name = d.get("Molecule_Name")
        if not name:
            continue
        out.append({
            "name": str(name).strip(),
            "smiles": d.get("SMILES_canonical"),
            "inchi_key": d.get("InChIKey"),
            "ik_skeleton": d.get("IK_skeleton"),
            "formula": d.get("Formula"),
            "molwt": d.get("MolWt_avg"),
            "anchor": d.get("Anchor_Primary"),
            "backbone": d.get("Backbone_Primary"),
            "doi": d.get("Source_DOI"),
            "pce": d.get("PCE_pct"),
        })
    wb.close()
    return out


def diff_against_canonical(
    molecules: list[MergedMolecule], canonical: list[dict] | None = None
) -> DiffResult:
    canonical = canonical if canonical is not None else load_canonical()
    res = DiffResult(n_new=len(molecules), n_old=len(canonical))
    if not canonical:
        return res

    # 建旧表索引
    by_ik: dict[str, dict] = {}
    by_norm: dict[str, dict] = {}
    for c in canonical:
        if c.get("inchi_key"):
            by_ik.setdefault(str(c["inchi_key"]), c)
        nn = normalize_name(c.get("name"))
        if nn:
            by_norm.setdefault(nn, c)

    used_old: set[int] = set()
    for m in molecules:
        hit = None
        how = ""
        if m.inchi_key and m.inchi_key in by_ik:
            hit, how = by_ik[m.inchi_key], "inchikey"
        else:
            for n in (m.names_all or [m.name_primary]):
                nn = normalize_name(n)
                if nn in by_norm:
                    hit, how = by_norm[nn], "normalized_name"
                    break

        if hit is None:
            res.new_only.append(m.name_primary)
            continue

        used_old.add(id(hit))
        res.matched.append((m.name_primary, hit["name"], m.molecule_key, how))
        res.matched_by[how] = res.matched_by.get(how, 0) + 1

        # 字段级对账：分子量差异 >2 Da 说明结构对不上
        st = m.structure or {}
        mw_new, mw_old = st.get("molwt_avg"), hit.get("molwt")
        if mw_new and mw_old:
            try:
                delta = abs(float(mw_new) - float(mw_old))
                if delta > 2.0:
                    res.field_mismatch.append({
                        "name": m.name_primary,
                        "old_name": hit["name"],
                        "field": "molwt",
                        "new": round(float(mw_new), 2),
                        "old": round(float(mw_old), 2),
                        "delta": round(delta, 2),
                    })
            except (TypeError, ValueError):
                pass
        # 锚定基团不一致
        a_new = (st.get("anchor_primary") or "").lower()
        a_old = str(hit.get("anchor") or "").lower()
        if a_new and a_old and a_new not in a_old and a_old not in a_new \
                and a_new not in {"unknown", "none"} and a_old not in {"unknown", "none"}:
            res.field_mismatch.append({
                "name": m.name_primary, "old_name": hit["name"],
                "field": "anchor", "new": a_new, "old": a_old,
            })

    for c in canonical:
        if id(c) not in used_old:
            res.old_only.append(c["name"])

    return res


def write_diff_report(run_paths, diff: DiffResult) -> Path:
    out = run_paths.reports / "diff_vs_canonical.md"
    d = diff
    lines = [
        "# 新流程 vs sams_canonical.xlsx 对账",
        "",
        f"- 旧表分子数: {d.n_old}",
        f"- 新表分子数: {d.n_new}",
        f"- 命中相同分子: {len(d.matched)} "
        f"({len(d.matched)/max(d.n_old,1)*100:.1f}% 的旧表被覆盖)",
        f"- 仅新表有: {len(d.new_only)}",
        f"- 仅旧表有: {len(d.old_only)}",
        "",
        "## 匹配方式",
        "",
        "| 方式 | 数量 |",
        "|---|---|",
    ]
    for k, v in sorted(d.matched_by.items(), key=lambda kv: -kv[1]):
        lines.append(f"| {k} | {v} |")

    if d.field_mismatch:
        lines += ["", "## 字段冲突（结构可能对不上，需人工看）", "",
                  "| 分子 | 旧名 | 字段 | 新值 | 旧值 | 差 |", "|---|---|---|---|---|---|"]
        for f in d.field_mismatch[:60]:
            lines.append(
                f"| {f['name']} | {f.get('old_name','')} | {f['field']} | "
                f"{f['new']} | {f['old']} | {f.get('delta','')} |"
            )

    if d.old_only:
        lines += ["", f"## 仅旧表有（{len(d.old_only)} 个，可能是新流程漏抓）", ""]
        for n in d.old_only[:100]:
            lines.append(f"- {n}")
        if len(d.old_only) > 100:
            lines.append(f"- ... 另有 {len(d.old_only)-100} 个")

    out.write_text("\n".join(lines), encoding="utf-8")
    return out

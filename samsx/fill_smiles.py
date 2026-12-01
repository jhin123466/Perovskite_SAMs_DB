"""从旧 canonical 库给新库补 SMILES（名字精确匹配 + RDKit 校验）。

## 为什么先做这一步

新库 1,961 个分子里 1,955 个没有 SMILES——这是设计使然（禁止 LLM 从名字反推结构）。
但项目里另有一个 **旧 canonical 库（316 个分子，全部有 SMILES + InChIKey）**，
是历史上人工整理 + MolScribe 识别的成果。

新库的 Top 分子（Me-4PACz 497 器件、2PACz 334、MeO-2PACz 294）大概率在里面。
先做名字精确匹配，**零成本、零风险**，能覆盖所有主力分子。

## 为什么不能模糊匹配

SAM 分子名差几个字符就是不同分子：
    Me-4PACz  vs  MeO-4PACz    ← 甲基 vs 甲氧基
    2PACz     vs  3PACz         ← 咔唑连接位点不同
    Ph-2PACz  vs  2PADCB        ← 公开库三方同错的经典坑

所以只用**归一化后的精确匹配**（normalize_name：小写、去空格/连字符/标点）。
不做编辑距离、不做子串。

## 为什么要 RDKit 复算校验

canonical 库里的 SMILES 可能有错（历史遗留）。匹配上的每一条都要：
    ① RDKit 能解析
    ② 分子量与 canonical 表记录的一致（相对误差 <1%）

不过就丢弃并记入报告——宁可少补，不可补错。

## 输出

    molecules_smiles.xlsx   补好 SMILES 的分子表（原 37 列 + smiles_source 列）
    smiles_match_report.md  匹配报告（命中/未命中/校验失败清单）
"""

from __future__ import annotations

import os

import sys
from pathlib import Path

import pandas as pd

# 允许直接跑
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from samsx.reconcile import normalize_name  # noqa: E402

CANONICAL = Path(r"C:\00_lym\project\Perovskite_SAMs_Research"
                 r"\01_mol_extraction\batch_extraction_20250610\sams_canonical.xlsx")
SAMS_DB = Path(os.environ.get("SAMSX_DB", r"C:\00_lym\project\AI_lab_project\data\sams_db"))


def _rdkit_check(smiles: str, expected_mw: float | None) -> tuple[bool, str, float | None]:
    """RDKit 复算校验。返回 (ok, reason, computed_mw)。"""
    try:
        from rdkit import Chem
        from rdkit.Chem import Descriptors
    except ImportError:
        return False, "rdkit_not_available", None

    try:
        mol = Chem.MolFromSmiles(str(smiles))
    except Exception as exc:  # noqa: BLE001
        return False, f"parse_error:{exc}", None
    if mol is None:
        return False, "parse_error:None", None

    mw = Descriptors.MolWt(mol)
    if expected_mw and expected_mw > 0:
        rel = abs(mw - float(expected_mw)) / float(expected_mw)
        if rel > 0.01:
            return False, f"mw_mismatch(calc={mw:.2f},expect={expected_mw:.2f})", mw
    return True, "", mw


def build_canonical_index() -> dict[str, dict]:
    """归一化名 → canonical 行。"""
    canon = pd.read_excel(CANONICAL)
    idx: dict[str, dict] = {}
    for _, r in canon.iterrows():
        name = str(r.get("Molecule_Name") or "").strip()
        if not name:
            continue
        key = normalize_name(name)
        if not key:
            continue
        # 同 key 冲突时保留第一个（canonical 内基本无重名）
        idx.setdefault(key, {
            "name": name,
            "smiles": r.get("SMILES_canonical"),
            "inchi_key": r.get("InChIKey"),
            "molwt": r.get("MolWt_avg"),
            "formula": r.get("Formula"),
        })
    return idx


def main() -> int:
    mol_path = SAMS_DB / "sams_molecules_clean.xlsx"
    if not mol_path.exists():
        print(f"找不到 {mol_path}")
        return 1

    xl = pd.ExcelFile(mol_path)
    sheets = {s: xl.parse(s) for s in xl.sheet_names}
    mol = sheets["molecules"]

    canon_idx = build_canonical_index()
    print(f"canonical 库: {len(canon_idx)} 个分子")

    # ── 匹配 + 校验 ──
    smiles_col = []
    inchi_col = []
    source_col = []
    reason_col = []
    n_hit = n_ok = 0
    failures: list[tuple[str, str]] = []

    for _, r in mol.iterrows():
        name = str(r.get("name_primary") or "").strip()
        # 已有 SMILES 的保留
        existing = r.get("smiles_canonical")
        if pd.notna(existing) and str(existing).strip():
            smiles_col.append(existing)
            inchi_col.append(r.get("inchi_key"))
            source_col.append("existing")
            reason_col.append("")
            continue

        key = normalize_name(name)
        cand = canon_idx.get(key)
        if not cand:
            smiles_col.append(None)
            inchi_col.append(None)
            source_col.append("")
            reason_col.append("no_canonical_match")
            continue

        n_hit += 1
        ok, reason, mw = _rdkit_check(cand["smiles"], cand["molwt"])
        if not ok:
            smiles_col.append(None)
            inchi_col.append(None)
            source_col.append("")
            reason_col.append(reason)
            failures.append((name, reason))
            continue

        n_ok += 1
        smiles_col.append(cand["smiles"])
        inchi_col.append(cand["inchi_key"])
        source_col.append("canonical_name_match")
        reason_col.append("")

    mol["smiles_canonical"] = smiles_col
    mol["inchi_key"] = inchi_col
    mol["smiles_source"] = source_col
    mol["smiles_issue"] = reason_col
    sheets["molecules"] = mol

    out = SAMS_DB / "sams_molecules_smiles.xlsx"
    with pd.ExcelWriter(out, engine="openpyxl") as xw:
        for name, df in sheets.items():
            df.to_excel(xw, sheet_name=name, index=False)

    # ── 报告 ──
    have = sum(1 for s in smiles_col if s)
    report = [
        "# SMILES 补全报告",
        "",
        f"- 新库分子总数: **{len(mol)}**",
        f"- 原有 SMILES: {len(mol) - n_hit - (len(mol) - have - n_hit)}",
        f"- canonical 名字命中: **{n_hit}**",
        f"- RDKit 校验通过: **{n_ok}**",
        f"- 校验失败: {len(failures)}",
        f"- **补全后总计有 SMILES: {have} / {len(mol)} ({have/len(mol)*100:.1f}%)**",
        "",
        "## 匹配方式",
        "",
        "归一化后精确匹配（`normalize_name`：小写、去空格/连字符/标点）。",
        "**不做模糊匹配** —— SAM 分子名差几个字符就是不同分子",
        "（Me-4PACz vs MeO-4PACz、2PACz vs 3PACz、Ph-2PACz vs 2PADCB）。",
        "",
        "## RDKit 校验",
        "",
        "每条匹配结果都要求：① RDKit 能解析 ② 分子量与 canonical 记录一致（相对误差 <1%）。",
        "不过即丢弃。",
        "",
    ]
    if failures:
        report += ["## 校验失败清单", "", "| 分子 | 原因 |", "|---|---|"]
        report += [f"| {n} | {r} |" for n, r in failures[:50]]
        report.append("")

    # 覆盖率按器件数加权（更重要）
    got = mol[mol["smiles_canonical"].notna()]
    dev_cov = (got["n_devices"].fillna(0).sum(), mol["n_devices"].fillna(0).sum())
    report += [
        "## 覆盖质量",
        "",
        "| 口径 | 覆盖 |",
        "|---|---|",
        f"| 分子数 | {have}/{len(mol)} ({have/len(mol)*100:.1f}%) |",
        f"| **器件数加权** | **{dev_cov[0]:.0f}/{dev_cov[1]:.0f} "
        f"({dev_cov[0]/max(dev_cov[1],1)*100:.1f}%)** |",
        "",
        "## 补全后 Top 15 分子",
        "",
        "| 分子 | 器件数 | SMILES |",
        "|---|---|---|",
    ]
    for _, r in got.sort_values("n_devices", ascending=False).head(15).iterrows():
        report.append(f"| {r['name_primary'][:30]} | {int(r['n_devices'] or 0)} | "
                      f"`{str(r['smiles_canonical'])[:55]}` |")

    (SAMS_DB / "smiles_match_report.md").write_text(
        "\n".join(report) + "\n", encoding="utf-8")

    print(f"\ncanonical 名字命中: {n_hit}")
    print(f"RDKit 校验通过:  {n_ok}")
    print(f"校验失败:        {len(failures)}")
    print(f"补全后总计:      {have}/{len(mol)} ({have/len(mol)*100:.1f}%)")
    print(f"器件加权覆盖:    {dev_cov[0]:.0f}/{dev_cov[1]:.0f} "
          f"({dev_cov[0]/max(dev_cov[1],1)*100:.1f}%)")
    print(f"\n输出: {out}")
    print(f"报告: {SAMS_DB / 'smiles_match_report.md'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

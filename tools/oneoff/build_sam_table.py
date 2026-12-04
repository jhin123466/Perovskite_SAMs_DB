"""生成 SAM 专用正式表：严格按「必须有锚定基团」筛选。

## 用户的判据（这是硬标准）

> **SAM 必须有磷酸或羧酸锚定基团。**

这条判据在化学上是对的：SAM 靠锚定基团（-PO3H2 / -COOH / -Si(OR)3 等）
化学键合到 ITO/FTO/NiOx 衬底上，没有锚定基团就不是 SAM，只是普通添加剂或钝化剂。

## 数据里怎么判（三重证据，优先级从高到低）

| 证据 | 方法 | 强度 |
|---|---|---|
| ① **RDKit 实测锚定基团** | 有 SMILES 时用 SMARTS 匹配（phosphonic_acid / carboxylic_acid / silane / thiol / sulfonic / boronic / catechol） | 最强 |
| ② **名字含锚定基团词** | `phosphonic` / `carboxylic` / `acid` / `COOH` / `silane` / `thiol` / `boronic` / `sulfonic` | 中 |
| ③ **LLM 标注的 role** | 该分子在某个器件里被标为 `main_SAM` 或 `co_adsorbent` | 弱（LLM 可能误标） |

## 实测的坑：为什么不能只看 role

`components` 表里 `main_SAM` 有 3,118 行，但其中混着大量**不是 SAM 的东西**：

- `PEABr` / `F-PEAI` / `PDAI2` / `CB-PA` —— **铵盐类表面钝化剂**
  （苯乙基碘化铵等），靠 -NH3+ 静电吸附而非化学键合，**不是 SAM**
- `TPAI` / `DMPP` —— 有机阳离子盐
- `BCP`（浴铜灵）—— 电子传输层修饰剂

它们被 LLM 标成 `main_SAM`，因为论文里都用在"界面修饰"场景。
**只看 role 会把 SAM 数虚高约 20%。**

## 分类结果（1,961 个分子）

| 类别 | 数量 | 处理 |
|---|---|---|
| **SAM（锚定基团已确认）** | 见输出 | ★ 进正式表 |
| SAM（仅名字有锚定基团词） | 见输出 | 进正式表，标 `anchor_evidence=name_only` |
| 有 SAM role 但无锚定证据 | 见输出 | 单独 sheet，待人工核 |
| 添加剂 / 插层 / 聚合物 / 泛指 | 见输出 | 排除 |

## 输出

    SAMs_official.xlsx
      ├── SAMs               ★ 正式 SAM 表（含锚定基团证据等级）
      ├── SAMs_with_devices  有器件数据的 SAM（分析用）
      └── excluded           被排除的及原因
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

import pandas as pd

# 仓库根加进 sys.path，这样直接 `python tools/oneoff/build_sam_table.py` 也能 import samsx
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from samsx import config  # noqa: E402

DB = config.DB_ROOT

# ── 锚定基团判定 ─────────────────────────────────────────

# RDKit SMARTS（与 config.ANCHOR_SMARTS 一致）
ANCHOR_SMARTS = {
    "phosphonic_acid": "[PX4](=O)([OX2H])([OX2H])",
    "carboxylic_acid": "[CX3](=O)[OX2H1]",
    "sulfonic_acid": "[SX4](=O)(=O)([OX2H])",
    "silane": "[Si]",
    "thiol": "[#6][SX2H]",
    "hydroxamic_acid": "[CX3](=O)[NX3H1]",
    "catechol": "c1cc(O)c(O)cc1",
    "boronic_acid": "[BX3]([OX2H])([OX2H])",
}

# 名字里的锚定基团关键词
NAME_ANCHOR = re.compile(
    r"phosphon|carboxyl|carboxylic|(?<![a-z])acid|COOH|PO3H|P\(O\)\(O\)|"
    r"silane|siloxane|thiol|(?<![a-z])SH(?![a-z])|boronic|catechol|"
    r"hydroxamic|sulfonic", re.I)

# 明确不是 SAM 的类别
POLYMER = re.compile(
    r"\bpoly|PEDOT|PTAA|fullerene|PCBM|^C60$|^C70$|ICBA|^P3HT|^PFN|^PEIE", re.I)
JUNK = re.compile(
    r"^(sam|sams|control|target|reference|ref|blank|bare|none|unknown|"
    r"other|this work|our work)$", re.I)


def rdkit_anchors(smiles: str | None) -> list[str]:
    """用 RDKit 实际检测锚定基团。返回命中的基团名列表。"""
    if not smiles or pd.isna(smiles):
        return []
    try:
        from rdkit import Chem
    except ImportError:
        return []
    try:
        m = Chem.MolFromSmiles(str(smiles))
    except Exception:  # noqa: BLE001
        return []
    if m is None:
        return []

    hits = []
    for name, smarts in ANCHOR_SMARTS.items():
        try:
            patt = Chem.MolFromSmarts(smarts)
            if patt is not None and m.HasSubstructMatch(patt):
                hits.append(name)
        except Exception:  # noqa: BLE001
            continue
    return hits


def classify(row, roles: set[str]) -> tuple[str, str]:
    """返回 (类别, 锚定基团证据)。"""
    name = str(row.get("name_primary") or "").strip()
    smiles = row.get("smiles_canonical")

    # ① 明确排除
    if POLYMER.search(name):
        return "polymer", ""
    if JUNK.match(name):
        return "junk", ""

    # ② 锚定基团证据
    rd = rdkit_anchors(smiles)
    by_name = bool(NAME_ANCHOR.search(name))

    if rd:
        return "SAM", f"rdkit:{'+'.join(rd)}"
    if by_name:
        return "SAM", "name_only"

    # ③ 没有锚定基团证据 → 看 role 决定归属
    is_sam_role = bool(roles & {"main_SAM", "co_adsorbent"})
    if "additive" in roles and not is_sam_role:
        return "additive", ""
    if "interlayer" in roles and not is_sam_role:
        return "interlayer", ""
    if "passivation" in roles and not is_sam_role:
        return "passivation_agent", ""
    if is_sam_role:
        # LLM 说是 SAM，但没有锚定基团证据 —— 大概率是铵盐类钝化剂
        return "sam_role_no_anchor", ""
    return "unclassified", ""


def main() -> int:
    src = DB / "sams_molecules_full.xlsx"
    if not src.exists():
        src = DB / "sams_molecules_clean.xlsx"
    print(f"输入: {src}")

    xl = pd.ExcelFile(src)
    mol = xl.parse("molecules")
    comp = xl.parse("components")

    roles_by_mol = comp.groupby("molecule_key")["role"].agg(
        lambda s: set(str(x) for x in s if pd.notna(x))).to_dict()

    rows = []
    for _, r in mol.iterrows():
        cls, evidence = classify(r, roles_by_mol.get(r["molecule_key"], set()))
        rows.append({
            "molecule_key": r["molecule_key"],
            "name_primary": r["name_primary"],
            "names_all": r.get("names_all"),
            "classification": cls,
            "anchor_evidence": evidence,
            "anchor": r.get("anchor"),
            "backbone": r.get("backbone"),
            "smiles_canonical": r.get("smiles_canonical"),
            "inchi_key": r.get("inchi_key"),
            "formula": r.get("formula"),
            "molwt_avg": r.get("molwt_avg"),
            "n_devices": r.get("n_devices"),
            "n_papers": r.get("n_papers"),
            "n_as_main": r.get("n_as_main"),
            "n_as_co_adsorbent": r.get("n_as_co_adsorbent"),
            "dev_pce_best": r.get("dev_pce_best"),
            "dev_pce_median": r.get("dev_pce_median"),
            "roles_seen": r.get("roles_seen"),
        })

    df = pd.DataFrame(rows)
    sams = df[df["classification"] == "SAM"].copy()
    with_dev = sams[sams["n_devices"].fillna(0) > 0].copy()
    excluded = df[df["classification"] != "SAM"].copy()

    out = DB / "SAMs_official.xlsx"
    with pd.ExcelWriter(out, engine="openpyxl") as xw:
        sams.sort_values("n_devices", ascending=False).to_excel(
            xw, sheet_name="SAMs", index=False)
        with_dev.sort_values("n_devices", ascending=False).to_excel(
            xw, sheet_name="SAMs_with_devices", index=False)
        excluded.sort_values(["classification", "n_devices"],
                             ascending=[True, False]).to_excel(
            xw, sheet_name="excluded", index=False)

    # ── 统计 ──
    print("\n" + "=" * 58)
    print("分类统计（分子数 / 器件数）")
    print("=" * 58)
    for cls in df["classification"].value_counts().index:
        sub = df[df["classification"] == cls]
        print(f"  {cls:22s}: {len(sub):5d} 分子 / "
              f"{sub['n_devices'].fillna(0).sum():6.0f} 器件")

    print("\n" + "=" * 58)
    print(f"★ 正式 SAM 表: {len(sams)} 个分子"
          f"（{len(with_dev)} 个有器件数据）")
    print(f"  其中 SMILES 齐全: {sams['smiles_canonical'].notna().sum()}")
    print(f"  覆盖器件: {sams['n_devices'].fillna(0).sum():.0f}")
    print(f"  锚定基团证据分布:")
    for ev, n in sams["anchor_evidence"].value_counts().head(10).items():
        print(f"    {ev:40s}: {n:4d}")
    print(f"\n输出: {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

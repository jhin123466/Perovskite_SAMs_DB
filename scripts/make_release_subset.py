#!/usr/bin/env python
"""从全量主表（SAMS_master）生成 269-SAM 发布子集。

## 269 这个数是怎么来的

`SAMS_master.xlsx` 有 3,909 行 / 606 个分子名，但其中一部分记录**没有 SMILES**——
名字是文献里的代号（如 `SAM-X`、`HTM-2`），既查不到结构也无法做结构特征。

发布子集的定义是：**只保留有 SMILES 的记录**，按 InChIKey 去重后的分子数 = 269。

    master           3,909 行 / 606 分子名
      ↓ 只留 smiles 非空
                        2,696 行
      ↓ 补算缺失的 InChIKey（71 行，14 个分子）
      ↓ 按 InChIKey 归并
                    269 分子 / 2,551 器件 / 359 论文 / 2,696 记录

## 为什么要补算 InChIKey

SMILES 有三个来源（canonical 库 / OPSIN / 图 OCR），只有 canonical 那条自带
InChIKey，另两个来源只写了 SMILES。不补算的话，同一结构会因「键为空」被当成
新分子重复建节点。补算用 RDKit 的 `MolToInchiKey`，与抽取时用的是同一算法。

## 用法

    python scripts/make_release_subset.py --master path/to/SAMs_master.xlsx \
        --out data/

输出：
    sams269_master.csv     2,696 行 × 29 列（一行 = 一个分子 × 一个器件）
    sams269_molecules.csv  269 行（分子聚合 + 结构描述符）
    release_manifest.json  口径与数字（供核对）
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd


def ensure_inchikey(df: pd.DataFrame) -> tuple[pd.DataFrame, int]:
    """给缺失 InChIKey 但 SMILES 可解析的行补算（原地修改后返回）。"""
    from rdkit import Chem
    from rdkit.Chem.inchi import MolToInchiKey

    need = df["inchi_key"].isna() | (df["inchi_key"].astype(str).str.len() <= 10)
    n_fixed = 0
    for i in df.index[need]:
        smi = df.at[i, "smiles"]
        if pd.isna(smi):
            continue
        mol = Chem.MolFromSmiles(str(smi))
        if mol is None:
            continue
        try:
            ik = MolToInchiKey(mol)
        except Exception:  # noqa: BLE001
            ik = ""
        if ik:
            df.at[i, "inchi_key"] = ik
            n_fixed += 1
    return df, n_fixed


def describe(smiles: str) -> dict:
    """RDKit 结构描述符（与 build_kg_ready 同一套，保证与 KG 节点一致）。"""
    from rdkit import Chem
    from rdkit.Chem import Descriptors, rdMolDescriptors
    from rdkit.Chem.rdMolDescriptors import CalcNumRotatableBonds
    from rdkit.Chem.Scaffolds import MurckoScaffold

    mol = Chem.MolFromSmiles(smiles) if isinstance(smiles, str) else None
    if mol is None:
        return {}
    try:
        scaffold = MurckoScaffold.MurckoScaffoldSmiles(mol=mol)
    except Exception:  # noqa: BLE001
        scaffold = ""
    return {
        "mw": round(Descriptors.MolWt(mol), 2),
        "formula": rdMolDescriptors.CalcMolFormula(mol),
        "num_rings": rdMolDescriptors.CalcNumRings(mol),
        "num_aromatic_rings": rdMolDescriptors.CalcNumAromaticRings(mol),
        "num_rotatable": CalcNumRotatableBonds(mol),
        "tpsa": round(rdMolDescriptors.CalcTPSA(mol), 2),
        "logp": round(Descriptors.MolLogP(mol), 2),
        "hbd": rdMolDescriptors.CalcNumHBD(mol),
        "hba": rdMolDescriptors.CalcNumHBA(mol),
        "heavy_atoms": mol.GetNumHeavyAtoms(),
        "scaffold_smiles": scaffold,
        "scaffold_key": scaffold,
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--master", required=True,
                    help="全量主表：.xlsx（SAMs_master.xlsx）或 .csv（sams_full_master.csv）")
    ap.add_argument("--sheet", default="master", help="xlsx 的 sheet 名（CSV 时忽略）")
    ap.add_argument("--out", default="data")
    args = ap.parse_args()

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    src = Path(args.master)
    if src.suffix.lower() == ".csv":
        master = pd.read_csv(src, encoding="utf-8-sig")
    else:
        master = pd.read_excel(src, sheet_name=args.sheet)
    print(f"全量主表: {len(master)} 行 / {master['molecule_name'].nunique()} 分子名 "
          f"/ {master['device_id'].nunique()} 器件")

    sub = master[master["smiles"].notna()].copy()
    print(f"只留有 SMILES 的: {len(sub)} 行")

    sub, n_fixed = ensure_inchikey(sub)
    print(f"补算 InChIKey: {n_fixed} 行")

    sub["mol_id"] = sub["inchi_key"].where(
        sub["inchi_key"].notna() & (sub["inchi_key"].astype(str).str.len() > 10),
        "NAME:" + sub["molecule_name"].astype(str),
    )

    # 分子聚合表
    rows = []
    for mol_id, g in sub.groupby("mol_id", sort=False):
        first = g.loc[g["smiles"].notna()].iloc[0]
        rows.append({
            "mol_id": mol_id,
            "inchi_key": first["inchi_key"],
            "name": first["molecule_name"],
            "all_names": " | ".join(sorted(set(g["molecule_name"].astype(str)))),
            "smiles": first["smiles"],
            "anchor": first["anchor"] if first["anchor"] != "unknown" else "",
            "backbone": first["backbone"] if first["backbone"] != "unknown" else "",
            "n_device_records": len(g),
            "n_devices": g["device_id"].nunique(),
            "n_papers": g["paper_id"].nunique(),
            "pce_best": round(g["pce"].max(), 2) if g["pce"].notna().any() else None,
            "pce_median": round(g["pce"].median(), 2) if g["pce"].notna().any() else None,
            **describe(first["smiles"]),
        })
    mols = pd.DataFrame(rows).sort_values("n_devices", ascending=False)

    sub.to_csv(out / "sams269_master.csv", index=False, encoding="utf-8-sig")
    mols.to_csv(out / "sams269_molecules.csv", index=False, encoding="utf-8-sig")

    manifest = {
        "definition": "SAMS_master 中 smiles 非空、按 InChIKey 归并",
        "source_rows": int(len(master)),
        "source_molecule_names": int(master["molecule_name"].nunique()),
        "records": int(len(sub)),
        "molecules": int(mols.shape[0]),
        "devices": int(sub["device_id"].nunique()),
        "papers": int(sub["paper_id"].nunique()),
        "inchikey_filled_rows": int(n_fixed),
        "smiles_coverage": 1.0,
        "pce_valid_rate": round(float(sub["pce_valid"].mean()), 4)
        if "pce_valid" in sub else None,
        "quote_verified_rate": round(float(sub["quote_verified"].mean()), 4)
        if "quote_verified" in sub else None,
        "anchor_counts": sub["anchor"].value_counts().to_dict(),
        "light_condition_counts": sub["light_condition"].value_counts().to_dict()
        if "light_condition" in sub else {},
    }
    (out / "release_manifest.json").write_text(
        json.dumps(manifest, indent=2, ensure_ascii=False), encoding="utf-8")

    print(f"→ {out/'sams269_master.csv'} ({len(sub)} 行)")
    print(f"→ {out/'sams269_molecules.csv'} ({len(mols)} 分子)")
    print(f"→ {out/'release_manifest.json'}")
    print(f"器件 {sub['device_id'].nunique()} / 论文 {sub['paper_id'].nunique()}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

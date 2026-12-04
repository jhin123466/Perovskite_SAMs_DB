"""Morgan 指纹 + Tanimoto 相似度边 —— 全项目唯一实现。

`build_kg_ready`（阈值 0.7，建 KG 的 similar_to 边）、`viz_kg` 与 `gephi`
（阈值 0.5，画分子景观图）都要算同一张相似度图。以前三处各写一份，
指纹参数（radius / nBits）容易各自漂移；现在统一走这里。

实测两种 RDKit 写法结果完全一致（269 分子，thr=0.7 → 234 条，thr=0.5 → 1867 条）：
    AllChem.GetMorganFingerprintAsBitVect(mol, 2, nBits=2048)   ← 已弃用
    AllChem.GetMorganGenerator(radius=2, fpSize=2048).GetFingerprint(mol)  ← 用这个
"""

from __future__ import annotations

import pandas as pd

MORGAN_RADIUS = 2
MORGAN_NBITS = 2048


def fingerprints(mol_df: pd.DataFrame):
    """返回 (fps, mol_ids)，跳过 SMILES 解析失败的行。

    mol_df 需要 `mol_id` 与 `smiles` 两列。
    """
    from rdkit import Chem
    from rdkit.Chem import AllChem

    gen = AllChem.GetMorganGenerator(radius=MORGAN_RADIUS, fpSize=MORGAN_NBITS)
    fps, ids = [], []
    for _, r in mol_df.iterrows():
        m = Chem.MolFromSmiles(str(r["smiles"]))
        if m is None:
            continue
        fps.append(gen.GetFingerprint(m))
        ids.append(r["mol_id"])
    return fps, ids


def similarity(mol_df: pd.DataFrame, thr: float) -> tuple[list[str], pd.DataFrame]:
    """返回 (参与计算的 mol_id 列表, Tanimoto ≥ thr 的边表)。

    mol_id 列表只含 SMILES 能被 RDKit 解析的分子 —— 解析不了的分子既不建边、
    也不应该出现在图里（否则是个没有结构的孤点）。
    """
    from rdkit import DataStructs

    fps, ids = fingerprints(mol_df)
    if len(fps) < 2:
        return ids, pd.DataFrame(columns=["src_mol_id", "dst_mol_id", "tanimoto"])

    rows = []
    for i in range(len(fps)):
        sims = DataStructs.BulkTanimotoSimilarity(fps[i], fps[i + 1:])
        for j, s in enumerate(sims, start=i + 1):
            if s >= thr:
                rows.append({"src_mol_id": ids[i], "dst_mol_id": ids[j],
                             "tanimoto": round(float(s), 3)})
    return ids, pd.DataFrame(rows)


def similarity_edges(mol_df: pd.DataFrame, thr: float) -> pd.DataFrame:
    """只要边表（build_kg_ready 用）。"""
    return similarity(mol_df, thr)[1]

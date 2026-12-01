#!/usr/bin/env python
"""5 分钟上手：读 269-SAM 发布表能做的六件事。

跑法（仓库根目录下）：

    python examples/quickstart.py

不需要 API key，只依赖 pandas / rdkit。
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
MASTER = ROOT / "data" / "sams269_master.csv"
MOLS = ROOT / "data" / "sams269_molecules.csv"


def rule(title: str) -> None:
    print(f"\n{'=' * 70}\n{title}\n{'=' * 70}")


def main() -> None:
    m = pd.read_csv(MASTER)
    mols = pd.read_csv(MOLS)

    # ── 1. 先看这张表有多大 ────────────────────────────────
    rule("1. 规模")
    print(f"记录（分子×器件）: {len(m):,}")
    print(f"分子（结构）    : {m['mol_id'].nunique()}")
    print(f"器件            : {m['device_id'].nunique():,}")
    print(f"论文            : {m['paper_id'].nunique()}")
    print(f"有 SMILES       : {m['smiles'].notna().mean():.1%}")

    # ── 2. ★ 一定要先按光照条件过滤 ────────────────────────
    # 室内光器件的中位 PCE 是 39%，叠层 29%，标准光照 20%。
    # 不过滤就把 39% 当成"最好的 SAM"了。
    rule("2. 光照条件分布（分析前必须过滤）")
    print(m["light_condition"].value_counts().to_string())
    ok = m[m["pce_valid"] & m["light_condition"].isin(["AM1.5", "unknown"])]
    print(f"\n标准光照 + PCE 合理: {len(ok):,} 条")

    # ── 3. 分子排名 ────────────────────────────────────────
    rule("3. 主力分子（标准光照，按器件数）")
    rank = (
        ok.groupby("molecule_name")
        .agg(n_devices=("device_id", "nunique"),
             n_papers=("paper_id", "nunique"),
             pce_best=("pce", "max"),
             pce_median=("pce", "median"))
        .sort_values("n_devices", ascending=False)
    )
    print(rank.head(10).round(2).to_string())

    # ── 4. 复合 SAM：一个器件多个分子 ──────────────────────
    # role 是「分子×器件」的属性：同一分子在纯器件里是 main_SAM，
    # 在复合器件里可能是 co_adsorbent。
    rule("4. 复合 SAM 组合（标准光照，器件数 ≥2）")
    comp = ok[ok["device_id"].duplicated(keep=False)]
    combos = (
        comp.groupby("device_id")
        .agg(mols=("molecule_name", lambda s: " + ".join(sorted(set(s)))),
             pce=("pce", "first"))
        .query("mols.str.contains(r'\\+')")
    )
    summary = (
        combos.groupby("mols")
        .agg(n_devices=("pce", "size"), pce_best=("pce", "max"),
             pce_median=("pce", "median"))
        .query("n_devices >= 2")
        .sort_values("pce_median", ascending=False)
    )
    print(summary.head(10).round(2).to_string())
    print("\n对照：纯 Me-4PACz 中位 "
          f"{ok.loc[ok['molecule_name'] == 'Me-4PACz', 'pce'].median():.2f} %")

    # ── 5. 结构描述符：拿 SMILES 做特征工程 ────────────────
    rule("5. 分子结构特征（RDKit 已算好，可直接用）")
    print(mols[["name", "mw", "logp", "tpsa", "num_aromatic_rings",
                "anchor", "n_devices"]].head(8).round(2).to_string(index=False))

    try:
        from rdkit import Chem
        from rdkit.Chem import Descriptors

        smi = mols["smiles"].iloc[0]
        mol = Chem.MolFromSmiles(smi)
        print(f"\n示例分子 {mols['name'].iloc[0]}: {smi}")
        print(f"  RDKit 重算 MW = {Descriptors.MolWt(mol):.2f}"
              f"（表内 {mols['mw'].iloc[0]:.2f}）")
    except ImportError:
        print("\n（未安装 rdkit，跳过结构重算示范：pip install rdkit）")

    # ── 6. 溯源：每一条都能回到原文那句话 ──────────────────
    rule("6. 溯源（这是本数据集的核心卖点）")
    row = m.iloc[0]
    print(f"分子 : {row['molecule_name']}")
    print(f"器件 : {row['device_id']}")
    print(f"性能 : PCE {row['pce']} % / Voc {row['voc']} V")
    print(f"DOI  : {row['doi']}")
    print(f"原文 : \"{row['evidence_quote']}\"")
    print(f"回查 : quote_verified={row['quote_verified']}")


if __name__ == "__main__":
    main()

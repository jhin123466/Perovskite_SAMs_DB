"""把所有信息压进一张「分子×器件」宽表——信息最纯净、行数最少。

## 用户要求

> 所有的数据能整理的全部迭代到最终表格里面去，信息越纯净越少越好

## 现状的问题

现在数据分散在 4 个文件、7 个 sheet：

    SAMs_final.xlsx
      ├── SAMs        1,816 行 × 16 列   分子
      ├── components  4,817 行 × 10 列   器件×分子关联
      ├── merge_log     125 行           归并日志
      └── opsin_fail    323 行           OPSIN 失败
    sams_molecules_clean.xlsx
      └── devices     4,887 行 × 31 列   器件
    SAMs_strict.xlsx
      └── SAMs_strict   548 行           严格 SAM
    samsx.sqlite                        11 表

要看"某个分子在某器件里的表现"，得 join 三个表。这不是"纯净"。

## 最终设计：一张宽表

**行** = 一条「器件×分子」记录（一个器件含 N 个分子就有 N 行）
**列** = 分子信息 + 器件信息 + 关联信息，全部展开

为什么不按器件做行：一个器件含多个分子时，
分子字段会变成 `mol1/mol2` 拼接字符串——反而更脏。
按关联做行，每行一个干净的 (分子, 器件) 对。

## 列筛选原则

**保留**（下游真的会用）：
  - 标识：mol_key, mol_name, smiles, inchi_key, anchor, backbone
  - 性能：pce, voc, jsc, ff, area
  - 条件：arch, stack_text, pvsk_comp, light_condition
  - 关联：role, ratio, is_primary
  - 溯源：paper_id, doi, evidence_quote
  - 质量：pce_valid, quote_verified

**删除**（噪音或可从上面推导）：
  - names_all（长字符串，mol_name 够了）
  - n_devices/n_papers/n_as_main/n_as_co_adsorbent（聚合量，用 groupby 能算）
  - dev_pce_best/dev_pce_median（同上）
  - merge_method/n_merged/smiles_source（过程信息，不进交付表）
  - area_bin（可从 area 分箱）
  - stack_sig（stack_text 的哈希，内部用）
  - annealing_temp_c / solvent / concentration_mM（填充率 1-3%，几乎全空）
  - confidence / flags（内部诊断字段）
  - evidence_line_start/end（quote 已能定位）
  - is_best/is_average（可保留，但填充有意义度低 → 保留 is_best 因为有用）

## 输出

    SAMs_master.xlsx      单 sheet 宽表（一行一个分子×器件）
    SAMs_master.csv       同内容 CSV（便于 pandas/git 读）
    molecules_summary.xlsx 分子聚合表（一行一个分子，从宽表 groupby 算）
"""

from __future__ import annotations

import os

import re
from pathlib import Path

import pandas as pd

DB = Path(os.environ.get("SAMSX_DB", r"C:\00_lym\project\AI_lab_project\data\sams_db"))
DELIV = DB / "01_deliverable"
INTER = DB / "04_intermediate"


def main() -> int:
    # ── 读输入 ──
    # SAMs_final.xlsx（InChIKey 归并后的分子表）已归档到 04_intermediate/
    # 它是构建主表的原料，不属于交付物。
    mol_src = INTER / "SAMs_final.xlsx"
    if not mol_src.exists():
        mol_src = DELIV / "SAMs_final.xlsx"
    mol = pd.read_excel(mol_src, sheet_name="SAMs")
    comp = pd.read_excel(mol_src, sheet_name="components")
    dev = pd.read_excel(INTER / "sams_molecules_clean.xlsx", sheet_name="devices")
    print(f"分子 {len(mol)} | 关联 {len(comp)} | 器件 {len(dev)}")

    # ── 器件表只留交付需要的列 ──
    DEV_KEEP = ["device_id", "paper_id", "doi", "condition_label",
                "pce", "voc", "jsc", "ff", "area",
                "arch", "stack_text", "pvsk_comp", "interface_role",
                "light_condition", "pce_valid", "pce_issue",
                "quote_verified", "evidence_quote", "is_best"]
    dev2 = dev[[c for c in DEV_KEEP if c in dev.columns]].copy()

    # ── 分子表只留交付需要的列 ──
    MOL_KEEP = ["molecule_key", "name_primary", "smiles_canonical",
                "inchi_key", "anchor", "backbone"]
    mol2 = mol[MOL_KEEP].copy()
    mol2 = mol2.rename(columns={"name_primary": "molecule_name",
                                "smiles_canonical": "smiles"})

    # ── 关联表 ──
    comp2 = comp[["device_id", "molecule_key", "role", "ratio",
                  "is_primary"]].copy()

    # ── 三表 join ──
    master = (comp2
              .merge(mol2, on="molecule_key", how="left")
              .merge(dev2, on="device_id", how="left"))
    print(f"已连上分子的行: {len(master)}")

    # ── ★ 补上「无分子归属」的器件（unresolved） ──
    # 【2026-11-26 修订】用户定稿：**表以分子为主，无分子信息的删掉**。
    # 理由：这张表的用途是「分子 → 器件表现」的映射。
    # 没有分子名的行无法回答任何分子相关的问题，只会稀释数据。
    # 那 739 个器件的数据仍完整保留在 02_layers/jsonl/L5_unresolved.jsonl 里，
    # 需要时可以回去查——所以删掉不丢信息。
    _unres_note = ""
    try:
        _unres = pd.read_json(DB / "02_layers" / "jsonl" / "L5_unresolved.jsonl",
                              lines=True)
        _covered = set(master["device_id"])
        _n_orphan = len(set(_unres["device_id"]) - _covered)
        _unres_note = (f"（另有 {_n_orphan} 个无分子归属的器件未纳入，"
                       f"见 02_layers/jsonl/L5_unresolved.jsonl）")
    except Exception:  # noqa: BLE001
        _n_orphan = 0

    # 只保留有分子名的行
    master = master[master["molecule_name"].notna()
                    & (master["molecule_name"] != "(未归属)")].copy()
    print(f"只保留有分子归属的行: {len(master)}"
          + (f"（删掉无分子信息 {_n_orphan} 个器件）" if _n_orphan else ""))
    print(f"合并后: {len(master)} 行 × {len(master.columns)} 列")

    # ── 列排序：分子 → 关联 → 器件 → 溯源 ──
    ORDER = [
        # 分子
        "molecule_name", "smiles", "inchi_key", "anchor", "backbone",
        "molecule_key",
        # 关联
        "role", "ratio", "is_primary",
        # 性能
        "pce", "voc", "jsc", "ff", "area",
        # 器件条件
        "arch", "stack_text", "pvsk_comp", "interface_role",
        "light_condition", "is_best",
        # 溯源
        "paper_id", "doi", "condition_label", "evidence_quote",
        # 质量
        "pce_valid", "pce_issue", "quote_verified",
        "device_id",
    ]
    ORDER = [c for c in ORDER if c in master.columns]
    extra = [c for c in master.columns if c not in ORDER]
    master = master[ORDER + extra]

    # ── 排序：按「分子器件数降序 → 分子名 → PCE 降序」 ──
    # 但 (未归属) 与 pce_valid=False 的排到最后，避免污染表头。
    cnt = master.groupby("molecule_name")["device_id"].transform("size")
    is_unassigned = master["molecule_name"].isin(["(未归属)", None]).fillna(False)
    is_invalid = ~master["pce_valid"].fillna(True).astype(bool)
    master = (master.assign(_n=cnt, _u=is_unassigned, _i=is_invalid)
              .sort_values(["_u", "_i", "_n", "molecule_name", "pce"],
                           ascending=[True, True, False, True, False])
              .drop(columns=["_n", "_u", "_i"])
              .reset_index(drop=True))
    master.insert(0, "row_id", range(1, len(master) + 1))

    # ── 写宽表 ──
    out_xlsx = DB / "SAMs_master.xlsx"
    out_csv = DB / "SAMs_master.csv"
    with pd.ExcelWriter(out_xlsx, engine="openpyxl") as xw:
        master.to_excel(xw, sheet_name="master", index=False)
    master.to_csv(out_csv, index=False, encoding="utf-8-sig")

    # ── 分子聚合表（从宽表算，不重复存） ──
    def _agg(g):
        valid = g[g["pce_valid"].astype(str).isin(["True", "1", "true"])]
        pce = valid["pce"].dropna()
        return pd.Series({
            "smiles": g["smiles"].dropna().iloc[0] if g["smiles"].notna().any() else None,
            "inchi_key": g["inchi_key"].dropna().iloc[0] if g["inchi_key"].notna().any() else None,
            "anchor": g["anchor"].dropna().iloc[0] if g["anchor"].notna().any() else None,
            "backbone": g["backbone"].dropna().iloc[0] if g["backbone"].notna().any() else None,
            "n_devices": g["device_id"].nunique(),
            "n_papers": g["paper_id"].nunique(),
            "n_as_main": (g["role"] == "main_SAM").sum(),
            "n_as_co_adsorbent": (g["role"] == "co_adsorbent").sum(),
            "pce_best": pce.max() if len(pce) else None,
            "pce_median": pce.median() if len(pce) else None,
            "n_valid_pce": len(pce),
        })

    summary = (master.groupby("molecule_name", sort=False)
               .apply(_agg, include_groups=False).reset_index())
    summary = summary.sort_values("n_devices", ascending=False).reset_index(drop=True)

    out_sum = DB / "SAMs_molecules.xlsx"
    with pd.ExcelWriter(out_sum, engine="openpyxl") as xw:
        summary.to_excel(xw, sheet_name="molecules", index=False)

    # ── 报告 ──
    print("\n" + "=" * 60)
    print(f"★ SAMs_master.xlsx    {len(master)} 行 × {len(master.columns)} 列")
    print(f"★ SAMs_molecules.xlsx {len(summary)} 行 × {len(summary.columns)} 列")
    print(f"\n列清单（{len(master.columns)} 个）:")
    for i, c in enumerate(master.columns, 1):
        n = master[c].notna().sum()
        print(f"  {i:2d}. {c:18s} 填充 {n:5d}/{len(master)} ({n/len(master)*100:5.1f}%)")
    print(f"\n输出:")
    print(f"  {out_xlsx}")
    print(f"  {out_csv}")
    print(f"  {out_sum}")
    print(f"\n文件大小:")
    for f in (out_xlsx, out_csv, out_sum):
        print(f"  {f.name}: {f.stat().st_size/1e6:.2f} MB")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

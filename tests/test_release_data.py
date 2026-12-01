#!/usr/bin/env python
"""发布数据自检：不依赖语料、不依赖 API key，纯读 data/ 下的 CSV。

跑法：

    python tests/test_release_data.py

目的是让任何拿到仓库的人，在 5 秒内确认「下载的数据没坏、口径没变」。
只断言与口径相关的事实性数字，不做统计推断。
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd

# Windows 控制台默认 GBK，中文与符号会抛 UnicodeEncodeError
try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:  # noqa: BLE001
    pass

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"

PASS = 0
FAIL = 0


def check(desc: str, cond: bool, detail: str = "") -> None:
    global PASS, FAIL
    if cond:
        PASS += 1
        print(f"  OK   {desc}")
    else:
        FAIL += 1
        print(f"  FAIL {desc}" + (f"  ← {detail}" if detail else ""))


def main() -> int:
    print("=" * 60)
    print("发布数据自检（269-SAM 子集）")
    print("=" * 60)

    master = pd.read_csv(DATA / "sams269_master.csv")
    mols = pd.read_csv(DATA / "sams269_molecules.csv")

    print("\n[1] 规模与口径")
    check("记录数 = 2,696", len(master) == 2696, f"得到 {len(master)}")
    check("结构数（mol_id）= 269", master["mol_id"].nunique() == 269,
          f"得到 {master['mol_id'].nunique()}")
    check("分子聚合表 269 行", len(mols) == 269, f"得到 {len(mols)}")
    check("器件数 = 2,551", master["device_id"].nunique() == 2551,
          f"得到 {master['device_id'].nunique()}")
    check("论文数 = 359", master["paper_id"].nunique() == 359,
          f"得到 {master['paper_id'].nunique()}")

    print("\n[2] 完整性")
    check("SMILES 100% 有值", master["smiles"].notna().all())
    check("evidence_quote 100% 有值", master["evidence_quote"].notna().all())
    check("doi 100% 有值", master["doi"].notna().all())
    check("quote_verified 100%", bool(master["quote_verified"].all()))

    print("\n[3] 取值范围")
    pce = master["pce"].dropna()
    check("PCE 落在 0–100", bool((pce >= 0).all() and (pce <= 100).all()),
          f"min={pce.min()} max={pce.max()}")
    # Voc > 3 V 不是错误：组件（mini-module）串联后电压可达 10 V 以上，
    # 这类记录一定带面积。真正的判据是「Voc 超 3 V 的必须有面积信息」。
    voc = master["voc"].dropna()
    modules = master[master["voc"] > 3]
    check("Voc > 3 V 的记录都是组件（有 area）",
          bool(modules["area"].notna().all()),
          f"{int(modules['area'].isna().sum())} 条缺 area")
    check("Voc > 3 V 的记录占比 < 3%",
          len(modules) / len(voc) < 0.03,
          f"得到 {len(modules) / len(voc):.2%}")
    check("单电池 Voc 全在 0.3–3 V",
          bool(((voc >= 0.3) & (voc <= 3)).sum() == (voc <= 3).sum()),
          f"min={voc.min()}")
    check("PCE 物理合理率 ≥ 0.95",
          float(master["pce_valid"].mean()) >= 0.95,
          f"得到 {master['pce_valid'].mean():.3f}")

    print("\n[4] 枚举值合法")
    check("role 取值合法",
          set(master["role"].dropna()) <= {"main_SAM", "co_adsorbent", "interlayer",
                                           "additive", "passivation"},
          str(set(master["role"].dropna())))
    check("light_condition 取值合法",
          set(master["light_condition"].dropna()) <= {"AM1.5", "unknown",
                                                      "indoor_led", "tandem"},
          str(set(master["light_condition"].dropna())))

    print("\n[5] 跨表一致性")
    check("主表 mol_id 全部出现在分子表",
          set(master["mol_id"]) <= set(mols["mol_id"]))
    check("分子表 n_devices 之和 ≥ 主表器件数（多对多）",
          int(mols["n_devices"].sum()) >= master["device_id"].nunique())
    check("主表行数 = 分子表 n_device_records 之和",
          len(master) == int(mols["n_device_records"].sum()),
          f"{len(master)} vs {mols['n_device_records'].sum()}")

    print("\n[6] manifest 与数据一致")
    manifest = json.loads((DATA / "release_manifest.json").read_text(encoding="utf-8"))
    check("manifest.records 一致", manifest["records"] == len(master))
    check("manifest.molecules 一致", manifest["molecules"] == len(mols))
    check("manifest.devices 一致", manifest["devices"] == master["device_id"].nunique())
    check("manifest.papers 一致", manifest["papers"] == master["paper_id"].nunique())

    print("\n[7] 知识图谱")
    kg = DATA / "kg"
    nm = pd.read_csv(kg / "nodes_molecules.csv")
    nd = pd.read_csv(kg / "nodes_devices.csv")
    emd = pd.read_csv(kg / "edges_mol_device.csv")
    check("分子节点 269", len(nm) == 269, f"得到 {len(nm)}")
    check("器件节点 2,551", len(nd) == 2551, f"得到 {len(nd)}")
    check("分子-器件边 2,696", len(emd) == 2696, f"得到 {len(emd)}")
    check("KG 分子节点与主表 mol_id 一致", set(nm["mol_id"]) == set(master["mol_id"]))
    check("graph.graphml 存在且非空", (kg / "graph.graphml").stat().st_size > 100_000)

    print("\n" + "=" * 60)
    print(f"通过 {PASS} / 失败 {FAIL}")
    print("=" * 60)
    return 0 if FAIL == 0 else 1


if __name__ == "__main__":
    sys.exit(main())

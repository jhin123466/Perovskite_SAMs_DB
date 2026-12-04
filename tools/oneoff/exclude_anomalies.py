"""剔除异常数据：室内光器件 + 锡基钙钛矿体系。

## 两类异常的性质完全不同（用户要求分开核实）

### 异常 1：TPA 系列 PCE 40%+ —— 室内光伏（iPV）

论文 `10.1002/adma.202523276`，4 个分子（TPA-RA / TPA-PH-RA / TPA-AN-RA / TPA-PH-RH）。

这类论文同时报告两套器件数据：

    标准光照（AM1.5G, 100 mW/cm²）: PCE 16–19%   ← 正常，应与全库统计
    室内光（400/800/1000 lux LED）: PCE 33–42%   ← 光强低、PCE 定义不同，不可混比

实测证据（原文引文）：
    "Under 800 lux, the TPA-PH-RA device delivered a V_OC = 1.01 V, J_sc = 0.1785 mA cm-2"
    注意 Jsc = 0.18 mA/cm² —— 比 AM1.5 条件的 20 mA/cm² 小两个数量级，
    因为 800 lux 的光强只有标准太阳光的约 1/400。

**处理**：只剔除 `light_condition == indoor_led` 的记录，保留同论文的 AM1.5 数据。
这不是"错数据"，是"不同测试条件下的数据"。

### 异常 2：BTI-MN 系列 PCE 5–8% —— 锡基钙钛矿（Sn-based）

论文 `10.1021/acsami.4c15688`，3 个分子（BTI-MN-b4/b8/b16）。

锡基钙钛矿（如 FASnI3）带隙约 1.4 eV，理论上限较低；
更关键的是 Sn²⁺ 极易氧化为 Sn⁴⁺，导致严重的非辐射复合和 Voc 损失。
该领域 PCE 长期徘徊在 5–13%，与铅基（25%+）不可直接比较。

**处理**：整个体系剔除（3 个分子、6 条记录）。
理由不是"数据错"，而是"不同材料体系，混入会拉低铅基体系的基准"。

## 为什么要精确剔除而不是按 PCE 一刀切

按 PCE 区间剔除（如"PCE > 35 或 < 10 的都删"）会误伤：
  - 宽带隙铅基器件真实 PCE 也有 <10% 的
  - 叠层器件真实 PCE 可达 30%+

必须按「测试条件」和「材料体系」两个维度判断，而不是数值大小。

## 输出

    SAMs_master.xlsx          主表（剔除后的版本，原版备份）
    SAMs_master_full.xlsx     剔除前的完整版（保留追溯）
    exclusion_log.csv         每一条被剔除的记录 + 原因（可审计）
"""

from __future__ import annotations

import shutil
import sys
from pathlib import Path

import pandas as pd

# 仓库根加进 sys.path，这样直接 `python tools/oneoff/exclude_anomalies.py` 也能 import samsx
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from samsx import config  # noqa: E402

DB = config.DB_ROOT
DELIV = DB / "01_deliverable"

# ── 异常 1：室内光器件（按论文 + 光照条件精确剔除）──
# 不只按 light_condition 删（那样会误删别的论文的室内光数据，
# 虽然那些也应该在别处处理），而是精确到这篇论文
IPV_DOIS = {"10.1002/adma.202523276"}

# ── 异常 2：锡基钙钛矿体系（整个体系剔除）──
TIN_DOIS = {"10.1021/acsami.4c15688"}


def main() -> int:
    src = DELIV / "SAMs_master.xlsx"
    m = pd.read_excel(src, sheet_name="master")
    print(f"原始: {len(m)} 行")

    # ── 备份完整版 ──
    full = DELIV / "SAMs_master_full.xlsx"
    if not full.exists():
        shutil.copy2(src, full)
        print(f"已备份完整版: {full.name}")

    excl_rows = []

    # ① 室内光：只删 indoor_led，保留同论文的 AM1.5 数据
    ipv_mask = (m["doi"].isin(IPV_DOIS)) & (m["light_condition"] == "indoor_led")
    n_ipv = int(ipv_mask.sum())
    if n_ipv:
        excl_rows.append(m[ipv_mask].assign(
            exclusion_reason="indoor_light_iPV",
            exclusion_detail="室内光伏：弱光测试（400-1000 lux），"
                             "PCE 定义与 AM1.5G 不可比"))
    print(f"① 室内光剔除: {n_ipv} 条")

    # ② 锡基钙钛矿：整个体系
    tin_mask = m["doi"].isin(TIN_DOIS)
    n_tin = int(tin_mask.sum())
    if n_tin:
        excl_rows.append(m[tin_mask].assign(
            exclusion_reason="tin_perovskite_system",
            exclusion_detail="锡基钙钛矿（Sn²⁺ 易氧化，带隙窄，"
                             "效率水平与铅基体系不可比）"))
    print(f"② 锡基体系剔除: {n_tin} 条")

    # ── 执行剔除 ──
    drop_mask = ipv_mask | tin_mask
    m2 = m[~drop_mask].copy()
    print(f"\n剔除后: {len(m2)} 行（减少 {len(m)-len(m2)} 条，"
          f"{(len(m)-len(m2))/len(m)*100:.1f}%）")

    # ── 写回 ──
    with pd.ExcelWriter(src, engine="openpyxl") as xw:
        m2.to_excel(xw, sheet_name="master", index=False)
    m2.to_csv(DELIV / "SAMs_master.csv", index=False, encoding="utf-8-sig")

    # ── 剔除日志 ──
    if excl_rows:
        log = pd.concat(excl_rows, ignore_index=True)
        cols = ["exclusion_reason", "exclusion_detail", "molecule_name",
                "doi", "pce", "voc", "jsc", "ff", "light_condition",
                "condition_label", "device_id", "evidence_quote"]
        log[[c for c in cols if c in log.columns]].to_csv(
            DELIV / "exclusion_log.csv", index=False, encoding="utf-8-sig")
        print(f"剔除日志: {DELIV/'exclusion_log.csv'}（{len(log)} 条）")

    # ── 统计 ──
    print(f"\n剔除后统计:")
    print(f"  唯一分子: {m2['molecule_name'].nunique()}")
    print(f"  唯一器件: {m2['device_id'].nunique()}")
    print(f"  有 SMILES: {m2['smiles'].notna().sum()} "
          f"({m2['smiles'].notna().sum()/len(m2)*100:.1f}%)")
    print(f"  PCE 范围: {m2['pce'].min():.2f} – {m2['pce'].max():.2f}")
    print(f"  PCE 中位: {m2['pce'].median():.2f}")
    print(f"  光照分布: {m2['light_condition'].value_counts().to_dict()}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

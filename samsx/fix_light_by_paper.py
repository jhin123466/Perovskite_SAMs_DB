"""论文级光照条件推断：修正逐条判定漏掉的室内光数据。

## 问题

`annotate_devices.py` 用**每条记录自己的文本**判断光照条件：

    condition_label / stack_text / pvsk_comp / evidence_quote

这对独立表述有效，但对「一句话覆盖多条记录」的情况会漏判。实测案例
`10.1021/acsami.5c24604`：

    原文一句话："PCEs of 41.92, 43.88, 43.19, and 42.12% were achieved in
                perovskite devices with bandgaps of 1.65, 1.68, 1.72, and 1.75 eV
                under 3000 K LED illumination"

    抽取结果（4 条记录，同一句引文）：
        43.88% → condition_label 含 "3000 K LED" → ✅ 标为 indoor_led
        43.19% → condition_label 只写 "1.72 eV"     → ❌ 标为 unknown
        42.12% → condition_label 只写 "1.75 eV"     → ❌ 标为 unknown
        41.92% → condition_label 只写 "1.65 eV"     → ❌ 标为 unknown

后果：这 3 条 40%+ 的室内光数据混进标准光照统计，把 PCE 上限拉到 43%。

## 修法：论文级推断

若一篇论文中**任一记录**被判定为 indoor_led，且该记录的引文/条件文本
与另一记录的引文高度相似（同一句话），则把后者也标为 indoor_led。

判据：
  ① 同一 DOI
  ② 该论文已有 indoor_led 记录
  ③ 两条记录的 evidence_quote 相似度 > 0.85（同一句原文）
  ④ 目标记录的 PCE 与该论文 indoor_led 记录的 PCE 量级相近（差 < 15 个百分点）

条件 ③ 是关键——只有同一句原文才说明是同一批数据。
条件 ④ 防止把同论文的正常 AM1.5 数据误标（如 22.86% 的 champion 器件）。

## 保守原则

只做「unknown → indoor_led」的升级，不反向修改已标定的值。
若一条记录已被标为 AM1.5 或 tandem，不动它。
"""

from __future__ import annotations

import os

import difflib
from pathlib import Path

import pandas as pd

DB = Path(os.environ.get("SAMSX_DB", r"C:\00_lym\project\AI_lab_project\data\sams_db"))
DELIV = DB / "01_deliverable"


def _sim(a: str, b: str) -> float:
    """两段引文的相似度（0-1）。"""
    a = str(a or "").strip()
    b = str(b or "").strip()
    if not a or not b:
        return 0.0
    return difflib.SequenceMatcher(None, a[:300], b[:300]).ratio()


def main() -> int:
    src = DELIV / "SAMs_master.xlsx"
    m = pd.read_excel(src, sheet_name="master")
    print(f"原始: {len(m)} 行")
    print(f"光照分布: {m['light_condition'].value_counts().to_dict()}")

    fixes = []

    # 逐论文处理
    for doi, g in m.groupby("doi"):
        indoor = g[g["light_condition"] == "indoor_led"]
        if not len(indoor):
            continue  # 该论文没有室内光记录，跳过

        unknown = g[g["light_condition"] == "unknown"]
        if not len(unknown):
            continue

        indoor_pces = indoor["pce"].dropna()
        for idx, r in unknown.iterrows():
            # ③ 找同论文里引文高度相似的 indoor 记录
            for _, ir in indoor.iterrows():
                s = _sim(r["evidence_quote"], ir["evidence_quote"])
                if s < 0.85:
                    continue
                # ④ PCE 量级检查
                if pd.notna(r["pce"]) and len(indoor_pces):
                    if abs(float(r["pce"]) - indoor_pces.median()) > 15:
                        continue
                # 命中 → 升级
                m.at[idx, "light_condition"] = "indoor_led"
                fixes.append({
                    "doi": doi,
                    "molecule_name": r["molecule_name"],
                    "pce": r["pce"],
                    "old_light": "unknown",
                    "new_light": "indoor_led",
                    "quote_sim": round(s, 3),
                    "matched_quote": str(ir["evidence_quote"])[:120],
                })
                break

    n_fix = len(fixes)
    print(f"\n论文级推断：修正 {n_fix} 条 unknown → indoor_led")

    if n_fix:
        # 写回
        with pd.ExcelWriter(src, engine="openpyxl") as xw:
            m.to_excel(xw, sheet_name="master", index=False)
        m.to_csv(DELIV / "SAMs_master.csv", index=False, encoding="utf-8-sig")

        pd.DataFrame(fixes).to_csv(
            DELIV / "light_fix_log.csv", index=False, encoding="utf-8-sig")
        print(f"修正日志: {DELIV/'light_fix_log.csv'}")

        for f in fixes:
            print(f"  {f['molecule_name']:12s} PCE={f['pce']:6.2f}  "
                  f"相似度={f['quote_sim']}  {f['doi']}")

    print(f"\n修正后光照分布: {m['light_condition'].value_counts().to_dict()}")
    print(f"PCE 范围: {m['pce'].min():.2f} – {m['pce'].max():.2f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

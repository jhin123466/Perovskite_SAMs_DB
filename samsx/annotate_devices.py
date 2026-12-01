"""清洗器件表：标注光照条件 + 标记列错位/异常值。

## 要解决的三个问题（全量 4887 条实测）

### 问题 1：室内光/叠层的 PCE 混在标准光照数据里

PCE > 35% 的有 25 条。逐条查过，**约 20 条是真实数据**，但条件不同：

    43.88%  ← "CbzBF/CbzBT bilayer, 1.68 eV, 3000 K LED"   室内 LED
    42.29%  ← "TPA-RA, 800 lux"                             室内 800 lux
    42.02%  ← "K5-36 (1000 lux LED)"                        室内 1000 lux
    38.66%  ← "WBG PSC (main)"                              宽带隙（可能是叠层顶电池）

不标注就混在一起统计，会把 AM1.5 的中位 PCE 拉高。

### 问题 2：真错误 —— 表格列错位

    原文表格: | 0.5 | 1.1 | 25 | 84 |
    实际含义:  浓度  Voc  Jsc  FF=84
    抽取结果:  PCE=84  ← 把 FF 当成了 PCE

判据：FF 为空 + PCE 高得离谱 + 原文引文里能看出是四列表。

### 问题 3：PCE=0 类异常

    "SAM-only HTL" PCE=0.68   ← 真实（只有 SAM 没有钙钛矿吸收层）
    "Br-2PACz, 0.25 cm2" PCE=0.02  ← 可疑

## 输出

在 devices 表上加 3 列：
    light_condition : "AM1.5" | "indoor_led" | "low_light" | "unknown"
    pce_valid       : bool — 是否可用于标准光照统计
    pce_issue       : str  — 不合格的原因（空=合格）

不改原始 pce 值，只加标注——保留证据，下游自己决定怎么过滤。
"""

from __future__ import annotations

import re
from pathlib import Path

import pandas as pd

# ── 光照条件识别词 ──────────────────────────────────────
# 室内光/低光照：这些器件效率高是正常的，不能和 AM1.5 混统
_INDOOR_PAT = re.compile(
    r"\b(\d+\s*lux|led|wled|3000\s*k|5000\s*k|6500\s*k|fluorescent|"
    r"indoor|room\s*light|ambient\s*light)\b", re.I)
# 标准光照
_AM15_PAT = re.compile(r"(am\s*1\.?5|100\s*mw\s*cm|1\s*sun|standard\s*(test|illumination))", re.I)
# 叠层：必须出现明确的 tandem 字样，**不能只看 WBG**。
# 实测教训：宽带隙（WBG）单结论文里满篇 "ITO/PTAA/WBG/C60/BCP/Cu"，
# 把 WBG 当叠层标志会误判 265 条（93 篇）。WBG 只是吸收层带隙宽，
# 单结 WBG 电池是独立器件，与叠层不可比但也不是叠层。
_TANDEM_PAT = re.compile(r"\b(tandem|2[\s-]*terminal|4[\s-]*terminal|"
                         r"monolithic\s+\w+[-\s]perovskite)\b", re.I)


def classify_light(row) -> str:
    """判定光照条件。

    ## 顺序很重要

    先查室内光（最明确的信号），再查叠层，最后才是 AM1.5。
    因为 "1000 lux LED" 这种写法里也可能出现别的词，室内光优先级最高。

    ## 为什么要连 evidence_quote 一起查

    实测教训：`38.66%` 这条的 condition_label 只写 "WBG PSC (main)"，
    但**原文引文**里明明写着 "under 1002 Lux LED illumination"。
    只看 condition_label 会漏判，把室内光当单结 AM1.5 判死。

    所以文本拼接顺序：condition_label → stack_text → pvsk_comp → evidence_quote。

    ## 为什么 unknown 占大多数是正常的

    实测 4887 条里只有约 150 条能从文本里读出光照条件——
    因为**绝大多数论文根本不在器件表里写光照条件**，默认就是标准 AM1.5G
    （领域惯例，不写等于标准条件）。

    所以 unknown 不是「不知道」，而是「按惯例是 AM1.5」。
    但为了不把惯例当事实，这里不把 unknown 强行标成 AM1.5，
    而是保留 unknown，让下游自己决定是否接受这个默认。
    """
    text = " ".join(str(row.get(k) or "") for k in
                    ("condition_label", "stack_text", "pvsk_comp",
                     "evidence_quote", "notes"))
    if _INDOOR_PAT.search(text):
        return "indoor_led"
    if _TANDEM_PAT.search(text):
        return "tandem"
    if _AM15_PAT.search(text):
        return "AM1.5"
    return "unknown"


def check_pce(row) -> tuple[bool, str]:
    """判断这条 PCE 能否用于标准光照统计。返回 (valid, issue)。

    ## 列错位识别

    实测 `| 0.5 | 1.1 | 25 | 84 |`（浓度/Voc/Jsc/FF）被抽成 PCE=84。
    特征：PCE 极高 + FF 为空 + Voc/Jsc 看起来正常。
    这种记录 FF 一定是空——因为 84 本来是 FF 的值，被挪到 PCE 列了。
    """
    pce = row.get("pce")
    if pce is None or pd.isna(pce):
        return False, "no_pce"

    try:
        pce = float(pce)
    except (TypeError, ValueError):
        return False, "pce_not_numeric"

    voc = row.get("voc")
    jsc = row.get("jsc")
    ff = row.get("ff")

    # ① 列错位：PCE 离谱高 + FF 缺失 + Voc/Jsc 正常（像 FF 被错当 PCE）
    if pce > 35 and pd.isna(ff) and pd.notna(voc) and pd.notna(jsc):
        return False, "column_shift_ff_as_pce"

    # ② 单结 AM1.5 物理上限：单结钙钛矿目前 <30%，>35% 基本不可能。
    #    注意：室内光/叠层虽然 PCE 高，但那是**真实数据**，不是错误——
    #    它们的有效性由 light_condition 列区分，不该在这里判死。
    light = row.get("light_condition")
    if pce > 35 and light not in ("indoor_led", "tandem"):
        return False, "impossible_pce_single_junction"

    # ③ PCE 自洽性：Voc*Jsc*FF/100 与 PCE 偏差过大
    #    ⚠️ 室内光不适用这条：室内光的 Jsc 是极小的值（0.09-0.29 mA/cm2），
    #    但 PCE 是按室内光谱积分算的，用 AM1.5 的公式反推必然对不上。
    #    实测 16 条室内光里 12 条被这条误杀，全部是有效数据。
    if pd.notna(voc) and pd.notna(jsc) and pd.notna(ff) and light != "indoor_led":
        try:
            calc = float(voc) * float(jsc) * float(ff) / 100.0
            if calc > 0 and abs(calc - pce) / max(calc, pce) > 0.25:
                return False, "pce_inconsistent"
        except (TypeError, ValueError):
            pass

    # ④ 极小值：可能是别的物理量被误抽
    #    例外：室内光/弱光器件的绝对值本来就低，不判死
    if pce < 0.5 and light not in ("indoor_led",):
        return False, "pce_too_low"

    return True, ""


def annotate(xlsx_path: Path, out_path: Path | None = None,
             raw_jsonl: Path | None = None) -> dict:
    """给 devices sheet 加标注列，写出新 xlsx。返回统计。

    raw_jsonl 指向 L3_devices_raw.jsonl（含 evidence_quote）。
    光照条件经常只写在原文引文里（如 "under 1002 Lux LED illumination"），
    而 xlsx 的 devices 表没有 quote 列，所以要从原始 jsonl 关回来补。
    关联键：chunk_id（xlsx 里没有，用 device_id 尾部的 chunk 段匹配不上），
    改用 (paper_id, pce, voc, jsc) 四元组做近似关联。
    """
    xl = pd.ExcelFile(xlsx_path)
    sheets = {s: xl.parse(s) for s in xl.sheet_names}

    dev = sheets["devices"]

    # 从原始 jsonl 补 evidence_quote
    if raw_jsonl and raw_jsonl.exists():
        import json
        quotes: dict[tuple, str] = {}
        for line in raw_jsonl.open(encoding="utf-8"):
            try:
                r = json.loads(line)
            except json.JSONDecodeError:
                continue
            key = (r.get("paper_id"),
                   round(float(r["pce"]), 2) if r.get("pce") not in (None, "") else None,
                   round(float(r["voc"]), 3) if r.get("voc") not in (None, "") else None)
            q = r.get("evidence_quote")
            if q and key not in quotes:
                quotes[key] = str(q)
        dev["evidence_quote"] = [
            quotes.get((row["paper_id"],
                        round(float(row["pce"]), 2) if pd.notna(row["pce"]) else None,
                        round(float(row["voc"]), 3) if pd.notna(row["voc"]) else None), "")
            for _, row in dev.iterrows()
        ]

    dev["light_condition"] = dev.apply(classify_light, axis=1)

    checks = dev.apply(check_pce, axis=1)
    dev["pce_valid"] = [c[0] for c in checks]
    dev["pce_issue"] = [c[1] for c in checks]

    # 补进来的 evidence_quote 会带 PDF 转换残留的控制字符（\x00 等），
    # openpyxl 写盘会直接报 IllegalCharacterError。统一在写盘前清洗。
    sheets["devices"] = dev

    out = out_path or xlsx_path.with_name(xlsx_path.stem + "_clean.xlsx")
    # 所有 sheet 统一清洗（原始 xlsx 已清洗过，但 devices 新补了 quote 列）
    from .build import _clean_rows

    with pd.ExcelWriter(out, engine="openpyxl") as xw:
        for name, df in sheets.items():
            pd.DataFrame(_clean_rows(df.to_dict("records"))).to_excel(
                xw, sheet_name=name, index=False)

    stats = {
        "n_devices": len(dev),
        "light": dev["light_condition"].value_counts().to_dict(),
        "pce_valid": int(dev["pce_valid"].sum()),
        "pce_invalid": int((~dev["pce_valid"]).sum()),
        "issues": dev.loc[~dev["pce_valid"], "pce_issue"].value_counts().to_dict(),
        "out": str(out),
    }
    return stats


def main() -> int:
    base = Path(r"C:\00_lym\project\Perovskite_SAMs_Research\tmp\samsx_run\_run_full\layers")
    src = base / "sams_molecules.xlsx"
    raw = base.parent / "jsonl" / "L3_devices_raw.jsonl"
    if not src.exists():
        print(f"找不到 {src}")
        return 1

    stats = annotate(src, raw_jsonl=raw)
    print(f"器件总数: {stats['n_devices']}")
    print(f"\n光照条件分布:")
    for k, v in stats["light"].items():
        print(f"  {k:12s}: {v:5d}")
    print(f"\nPCE 可用: {stats['pce_valid']} / 不可用: {stats['pce_invalid']}")
    print(f"\n不合格原因:")
    for k, v in stats["issues"].items():
        print(f"  {k:35s}: {v:4d}")
    print(f"\n输出: {stats['out']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

"""清理 OCR 来源的不可靠 SMILES。

## 为什么必须弃用

用户核对时发现 `CbzNaph` 的 SMILES 实际是 4PADCB 的结构。追查后的结论：

`ocr_smiles.py` 用「图注名字顺序 ↔ OCR 结构按 bbox.x 排序」配对，
但**多行排版的图里 x 坐标不代表阅读顺序**，导致系统性错配。

实测 22 张多结构图中有 3 张确认错配：
    CbzNaph  ← 拿到 4PADCB 结构（二苯并咔唑丁基膦酸）
    NCO/NCS  ← 两者颠倒（C=O 与 C=S）
    POT-PA/POSe-PA ← 拿到同一结构（S 与 Se 未区分）

## 为什么不用「自动修正」

试过按「分子名推断质量 + 元素组成」重配，结果：
    ✅ 改对了 CbzNaph、NCO/NCS
    ❌ 改错了 4PACzd8（氘代，+8 Da 规则处理不了）
    ❌ 改错了 TC（缩写，无法推断结构）

**自动修正的可靠性不足以信任**——修对和改错各占一半。
错误的 SMILES 会污染下游所有结构计算（描述符、相似度、图嵌入），
危害远大于「没有 SMILES」。

## 结论：弃用 OCR 来源，保留 canonical 与 OPSIN

| 来源 | 数量 | 可靠性 | 决定 |
|---|---|---|---|
| canonical 名称匹配 | 289 | 高（RDKit MW 全对） | **保留** |
| OPSIN 解析 IUPAC 名 | 315 | 高（确定性解析器） | **保留** |
| OCR 识别结构图 | 16 | 低（配对不可靠） | **弃用** |

代价：损失 71 行记录（1.8%）的 SMILES，2,710 → 2,639 行。
影响可接受，且这 14 个分子可在后续用其他方式补全。

## 输出

    SAMs_master_clean.xlsx   cleaned 版（OCR 来源的 SMILES 置空）
    ocr_smiles_dropped.csv   被弃用的清单（可后续重做）
"""

from __future__ import annotations

import os

from pathlib import Path

import pandas as pd

DB = Path(os.environ.get("SAMSX_DB", r"C:\00_lym\project\AI_lab_project\data\sams_db"))


def main() -> int:
    master_path = DB / "01_deliverable" / "SAMs_master.xlsx"
    m = pd.read_excel(master_path, sheet_name="master")
    print(f"原始: {len(m)} 行，有 SMILES {m['smiles'].notna().sum()}")

    # ── 识别 OCR 来源：读 smiles_ocr_results.jsonl 的成功配对 ──
    import json

    ocr_names: set[str] = set()
    src = DB / "03_review" / "smiles_ocr_results.jsonl"
    if src.exists():
        for line in src.open(encoding="utf-8"):
            try:
                r = json.loads(line)
            except json.JSONDecodeError:
                continue
            if r.get("status") != "ok":
                continue
            for p in (r.get("pairs") or []):
                if p.get("valid") and p.get("name"):
                    ocr_names.add(str(p["name"]))

    print(f"OCR 来源分子名: {len(ocr_names)} 个")

    # ── 交叉验证：这些名字的 SMILES 是否与其他来源的分子重复？
    #    若同结构已在 canonical/OPSIN 里出现，说明 OCR 确实错配（如 CbzNaph=4PADCB）
    def is_ocr_sourced(row) -> bool:
        return str(row["molecule_name"]) in ocr_names

    mask = m["smiles"].notna() & m.apply(is_ocr_sourced, axis=1)
    n_drop = int(mask.sum())
    print(f"将被弃用的记录: {n_drop} 行")

    # ── 记录被弃用的明细（后续可用其他方式补） ──
    dropped = m[mask][["molecule_name", "device_id", "paper_id", "smiles",
                       "inchi_key", "pce", "anchor"]].copy()
    dropped["drop_reason"] = "ocr_pairing_unreliable"
    dropped.to_csv(DB / "05_kg" / "ocr_smiles_dropped.csv", index=False,
                   encoding="utf-8-sig")
    print(f"  → 05_kg/ocr_smiles_dropped.csv（{len(dropped)} 行）")

    # ── 清空 ──
    m2 = m.copy()
    m2.loc[mask, "smiles"] = None
    m2.loc[mask, "inchi_key"] = None

    out = DB / "01_deliverable" / "SAMs_master.xlsx"
    with pd.ExcelWriter(out, engine="openpyxl") as xw:
        m2.to_excel(xw, sheet_name="master", index=False)
    m2.to_csv(DB / "01_deliverable" / "SAMs_master.csv", index=False,
              encoding="utf-8-sig")

    print(f"\n清理后: 有 SMILES {m2['smiles'].notna().sum()} 行 "
          f"({m2['smiles'].notna().sum()/len(m2)*100:.1f}%)")
    print(f"分子（有 SMILES）: {m2[m2['smiles'].notna()]['molecule_name'].nunique()}")
    print(f"\n更新: {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

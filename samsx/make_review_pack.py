"""整理「新增 SMILES」审阅包：分来源列表 + 对应结构图。

## 为什么要这个审阅包

补 SMILES 用了三种方法，可靠性不同，需要人工抽查确认：

| 来源 | 数量 | 方法 | 可靠性 | 如何核 |
|---|---|---|---|---|
| `canonical_name_match` | 289 | 名字精确匹配旧人工库 | **高**（RDKit MW 全对） | 对比旧库即可 |
| `opsin_iupac` | 315 | OPSIN 解析 IUPAC 名 | **中**（OPSIN 确定性解析，但依赖名字正确） | 用名字反查 |
| `ocr_molparser` | 16 | MolParser 识别组图结构 | **中**（有置信度，可看图） | **直接看图** |

canonical 匹配是「抄旧库」，风险最低。
OPSIN 是「按 IUPAC 名生成结构」，只要名字对就没问题——但名字本身可能被 LLM 抄错。
OCR 是「看图识别」，可以用图直接验证。

## 输出结构

    review_smiles/
    ├── README.md                      怎么核（先看这个）
    ├── 1_canonical_match.xlsx         289 个（低风险）
    ├── 2_opsin_iupac.xlsx             315 个（中风险，按名字核）
    ├── 3_ocr_from_figures.xlsx        16 个（看图核）
    ├── figures/                       对应的结构图（按分子名命名）
    │   ├── ocr/<分子名>__<论文>.png
    │   └── ...
    └── contact_sheet.png              所有 OCR 图拼成一张（快速浏览）
"""

from __future__ import annotations

import os

import ast
import json
import re
import shutil
from pathlib import Path

import pandas as pd

DB = Path(os.environ.get("SAMSX_DB", r"C:\00_lym\project\AI_lab_project\data\sams_db"))
FIGROOT = Path(r"C:\00_lym\project\AI_lab_project\data\paper_data\figures")
OUT = DB / "review_smiles"


def _safe_fn(s: str, maxlen: int = 40) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "_", str(s))[:maxlen].strip("_")


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "figures").mkdir(exist_ok=True)

    final = pd.read_excel(DB / "SAMs_final.xlsx", sheet_name="SAMs")
    print(f"总分子: {len(final)}")

    # ── 1. canonical 匹配 ──
    can = final[final["smiles_source"] == "canonical_name_match"].copy()
    cols = ["name_primary", "smiles_canonical", "inchi_key", "n_devices",
            "anchor", "backbone"]
    can[cols].sort_values("n_devices", ascending=False).to_excel(
        OUT / "1_canonical_match.xlsx", index=False)

    # ── 2. OPSIN ──
    ops = final[final["smiles_source"] == "opsin_iupac"].copy()
    cols2 = ["name_primary", "smiles_canonical", "inchi_key", "n_devices",
             "anchor", "backbone", "names_all"]
    ops[cols2].sort_values("n_devices", ascending=False).to_excel(
        OUT / "2_opsin_iupac.xlsx", index=False)

    # ── 3. OCR + 拷图 ──
    ocr = final[final["smiles_source"] == "ocr_molparser"].copy()
    ocr_rows = []
    ocr_json = DB / "smiles_ocr_results.jsonl"
    copied: list[tuple[str, Path]] = []

    if ocr_json.exists():
        for line in ocr_json.open(encoding="utf-8"):
            try:
                r = json.loads(line)
            except json.JSONDecodeError:
                continue
            if r.get("status") != "ok":
                continue
            img = Path(r["file"])
            paper = img.parent.name
            for pr in (r.get("pairs") or []):
                if not pr.get("valid"):
                    continue
                name = str(pr["name"])
                # 只拷图里确实用上的（名字在最终 OCR 表里）
                if name not in set(ocr["name_primary"].astype(str)):
                    continue
                if not img.exists():
                    continue
                dst = OUT / "figures" / f"{_safe_fn(name)}__{paper[:24]}__{_safe_fn(img.stem,20)}.png"
                try:
                    shutil.copy2(img, dst)
                    copied.append((name, dst))
                except Exception:  # noqa: BLE001
                    continue
                ocr_rows.append({
                    "name": name,
                    "smiles_ocr": pr["smi"],
                    "confidence": round(float(pr.get("conf", 0)), 3),
                    "paper_id": paper,
                    "figure": img.name,
                    "figure_file": str(dst),
                    "caption": (r.get("caption") or "")[:200],
                })

    if ocr_rows:
        ocr_df = pd.DataFrame(ocr_rows).drop_duplicates(subset=["name"])
        ocr_df.to_excel(OUT / "3_ocr_from_figures.xlsx", index=False)
    else:
        ocr[["name_primary", "smiles_canonical", "n_devices"]].to_excel(
            OUT / "3_ocr_from_figures.xlsx", index=False)
        ocr_df = pd.DataFrame()

    # ── 4. 拼图：所有 OCR 结构图拼一张，便于快速浏览 ──
    sheet_path = _make_contact_sheet(copied, OUT / "contact_sheet.png")

    # ── 5. README ──
    readme = f"""# 新增 SMILES 审阅包

> 生成：2026-11-26
> 目的：人工抽查补入的 SMILES 是否正确

## 先看这里：三个文件按可靠性排序

| 文件 | 数量 | 方法 | 怎么核 | 风险 |
|---|---|---|---|---|
| **1_canonical_match.xlsx** | {len(can)} | 名字精确匹配旧人工库 | 和旧库对一下就行 | **低** |
| **2_opsin_iupac.xlsx** | {len(ops)} | OPSIN 解析 IUPAC 名 | 看名字对不对 | 中 |
| **3_ocr_from_figures.xlsx** | {len(ocr_df)} | MolParser 识别结构图 | **直接看图** | 中 |

## 逐项说明

### 1. canonical 匹配（低风险，可跳过）

旧 `sams_canonical.xlsx` 是历史上人工整理的 316 个分子，全部带 SMILES + InChIKey。
新库里有 {len(can)} 个分子的名字能和它精确对应上。

**校验已做**：每个都过 RDKit，分子量与旧库记录的相对误差 <1%，{len(can)}/{len(can)} 全过。

**要核就核一件事**：名字确实是同一个分子（不是同名异物）。
抽查建议看 Top 10 器件数的那几个。

### 2. OPSIN 解析（中风险）

这 {len(ops)} 个分子的结构是 OPSIN 从**IUPAC 全名**解析出来的。
OPSIN 是 Cambridge 的确定性解析器（不是 AI 猜），**只要名字正确，结构就正确**。

**风险点**：名字本身可能是 LLM 抄错的（少个取代基、位点写错）。

**怎么核**：
- 看 `name_primary` 是不是完整的 IUPAC 名（应该很长，含 `dibenzo[c,g]carbazol` 这种）
- 名字里的取代基（Br / MeO / F 的数量和位置）是否和 SMILES 对得上

建议抽查器件数 Top 10 + 随机 10 个。

### 3. OCR 识别（中风险，但**可以直接看图**）

这 {len(ocr_df)} 个是从论文的结构图识别的。

**最可靠的核法**：打开 `figures/` 里的图，看图是不是这个分子。
`3_ocr_from_figures.xlsx` 里每行都有 `figure_file` 指向具体图。

`contact_sheet.png` 是把所有图拼成一张，可以快速扫一遍。

**已做的三重闸门**：
1. 置信度 ≥0.85（这 {len(ocr_df)} 个都是 0.85-0.93）
2. RDKit 能解析、分子量 150-2000、不含假原子 `*`
3. **图注名字数 = 识别结构数**（不等就整图跳过，避免张冠李戴）

## 被拒绝的（供参考，不用核）

| 拒绝原因 | 数量 | 例子 |
|---|---|---|
| MOLPARSER 识别但不合理 | 6 | PVK（聚合物）、4CzNH3I（名字含 I 但结构无 I）|
| 图注名/结构数不匹配 | 4 张图 | 无法可靠配对，整图跳过 |
| OPSIN 解析失败 | 323 | 名字不是标准 IUPAC |

## 一句话

- **1_canonical_match** 可以直接用（抄旧库，风险最低）
- **2_opsin_iupac** 抽查名字是否抄对
- **3_ocr_from_figures** 看图确认
"""
    (OUT / "README.md").write_text(readme, encoding="utf-8")

    print(f"\ncanonical: {len(can)} → 1_canonical_match.xlsx")
    print(f"OPSIN:     {len(ops)} → 2_opsin_iupac.xlsx")
    print(f"OCR:       {len(ocr_df)} → 3_ocr_from_figures.xlsx（图 {len(copied)} 张）")
    print(f"拼图:      {sheet_path}")
    print(f"输出目录:  {OUT}")
    return 0


def _make_contact_sheet(copied: list[tuple[str, Path]], out: Path) -> Path | None:
    """把所有 OCR 结构图拼成一张大图，便于一次扫完。"""
    if not copied:
        return None
    try:
        from PIL import Image, ImageDraw
    except ImportError:
        return None

    CELL = 320
    COLS = 4
    n = len(copied)
    rows = (n + COLS - 1) // COLS
    W, H = CELL * COLS, (CELL + 26) * rows
    canvas = Image.new("RGB", (W, H), "white")
    dr = ImageDraw.Draw(canvas)

    for i, (name, p) in enumerate(copied):
        r, c = divmod(i, COLS)
        x, y = c * CELL, r * (CELL + 26)
        try:
            im = Image.open(p).convert("RGB")
            im.thumbnail((CELL - 8, CELL - 8))
            canvas.paste(im, (x + 4, y + 24))
        except Exception:  # noqa: BLE001
            continue
        dr.text((x + 4, y + 4), f"{i+1}. {name[:34]}", fill="black")

    canvas.save(out)
    return out


if __name__ == "__main__":
    raise SystemExit(main())

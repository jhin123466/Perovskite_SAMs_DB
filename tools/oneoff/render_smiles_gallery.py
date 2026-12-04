"""画所有有 SMILES 的分子结构图（分页拼图，便于人工审核）。

## 为什么要这个

补了 625 个 SMILES，逐条看 SMILES 字符串没法判断对错——
化学结构的对错只能看图形。这里用 RDKit 渲染成标准 2D 结构式，
每页 48 个（8×6），带分子名/MW/器件数/来源标记。

## 分页策略

按**器件数降序**排，所以：

    第 1 页 = 最常用的分子（Me-4PACz、2PACz 这些）← 优先核这些
    最后几页 = 只有 1 篇论文提过、0 个器件的长尾

## 每格标注

    ┌─────────────────┐
    │    [结构式]      │
    │                 │
    │ 12. Me-4PACz    │  ← 序号. 名字
    │ MW331 d497 [C]  │  ← MW, 器件数, 来源标记
    └─────────────────┘

来源标记：
    [C] canonical 匹配（抄旧人工库，最可靠）
    [O] OPSIN 解析 IUPAC 名
    [R] OCR 识别结构图
    [E] 原有

## 输出

    smiles_gallery/
    ├── page_01.png ... page_NN.png    分页拼图（1600×1400/页）
    └── index.xlsx                      序号→分子名→页码 的索引
"""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

# 仓库根加进 sys.path，这样直接 `python tools/oneoff/render_smiles_gallery.py` 也能 import samsx
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from samsx import config  # noqa: E402

DB = config.DB_ROOT
OUT = DB / "smiles_gallery"

# 每页布局
COLS, ROWS = 8, 6
CELL_W, CELL_H = 200, 230      # 单格像素
LABEL_H = 42                    # 底部文字区
PAD = 6


def render_grid(records: list[dict], page_no: int, out_dir: Path) -> Path | None:
    """渲染一页拼图。"""
    try:
        from PIL import Image, ImageDraw, ImageFont
        from rdkit import Chem
        from rdkit.Chem import Draw
        from rdkit.Chem import Descriptors
    except ImportError as e:
        print("缺少依赖:", e)
        return None

    W = COLS * CELL_W
    H = ROWS * (CELL_H + LABEL_H)
    canvas = Image.new("RGB", (W, H), "white")
    dr = ImageDraw.Draw(canvas)

    try:
        font = ImageFont.truetype("arial.ttf", 13)
        font_s = ImageFont.truetype("arial.ttf", 11)
    except Exception:  # noqa: BLE001
        font = ImageFont.load_default()
        font_s = font

    src_tag = {"canonical_name_match": "C", "opsin_iupac": "O",
               "ocr_molparser": "R", "existing": "E"}
    src_color = {"C": (0, 100, 0), "O": (180, 90, 0),
                 "R": (150, 0, 0), "E": (0, 0, 150)}

    for i, rec in enumerate(records):
        r, c = divmod(i, COLS)
        x0 = c * CELL_W
        y0 = r * (CELL_H + LABEL_H)

        # 结构图
        mol = Chem.MolFromSmiles(rec["smiles"])
        if mol is not None:
            try:
                from rdkit.Chem.Draw import rdMolDraw2D
                drawer = rdMolDraw2D.MolDraw2DCairo(CELL_W - 8, CELL_H - 8)
                drawer.drawOptions().padding = 0.05
                drawer.drawOptions().bondLineWidth = 2
                rdMolDraw2D.PrepareAndDrawMolecule(drawer, mol)
                drawer.FinishDrawing()
                from io import BytesIO
                im = Image.open(BytesIO(drawer.GetDrawingText())).convert("RGB")
                canvas.paste(im, (x0 + 4, y0 + 4))
            except Exception:  # noqa: BLE001
                dr.text((x0 + 10, y0 + 40), "(render fail)", fill="red", font=font_s)

        # 分隔线
        dr.rectangle([x0, y0, x0 + CELL_W - 1, y0 + CELL_H + LABEL_H - 1],
                     outline=(200, 200, 200))

        # 文字
        mw = ""
        if mol is not None:
            try:
                mw = f"MW{Descriptors.MolWt(mol):.0f}"
            except Exception:  # noqa: BLE001
                pass
        tag = src_tag.get(rec.get("src", ""), "?")
        idx = rec.get("idx", i + 1)
        name = rec["name"]
        if len(name) > 22:
            name = name[:21] + "…"

        ty = y0 + CELL_H + 2
        dr.text((x0 + 4, ty), f"{idx}. {name}", fill="black", font=font)
        dr.text((x0 + 4, ty + 16), f"{mw}  dev:{rec.get('nd', 0)}",
                fill=(80, 80, 80), font=font_s)
        dr.text((x0 + CELL_W - 20, ty + 16), f"[{tag}]",
                fill=src_color.get(tag, (0, 0, 0)), font=font_s)

    # 页眉
    out = out_dir / f"page_{page_no:02d}.png"
    canvas.save(out)
    return out


def main() -> int:
    final = pd.read_excel(DB / "SAMs_final.xlsx", sheet_name="SAMs")
    got = final[final["smiles_canonical"].notna()].copy()
    got = got.sort_values("n_devices", ascending=False).reset_index(drop=True)
    print(f"有 SMILES 的分子: {len(got)}")

    # 先校验所有 SMILES 能解析
    from rdkit import Chem
    valid = []
    bad = []
    for i, r in got.iterrows():
        smi = str(r["smiles_canonical"])
        if Chem.MolFromSmiles(smi) is None:
            bad.append(smi)
            continue
        valid.append({
            "idx": len(valid) + 1,
            "name": str(r["name_primary"]),
            "smiles": smi,
            "nd": int(r["n_devices"] or 0),
            "src": str(r.get("smiles_source") or ""),
        })
    print(f"可渲染: {len(valid)} | 解析失败: {len(bad)}")
    if bad:
        print("  失败样例:", bad[:3])

    OUT.mkdir(parents=True, exist_ok=True)
    per_page = COLS * ROWS
    pages = []
    for p in range(0, len(valid), per_page):
        batch = valid[p:p + per_page]
        page_no = p // per_page + 1
        f = render_grid(batch, page_no, OUT)
        if f:
            pages.append(f)
            print(f"  page_{page_no:02d}.png  {len(batch)} 个  "
                  f"({batch[0]['name'][:25]} … {batch[-1]['name'][:25]})")

    # 索引
    idx_rows = []
    for p, rec in enumerate(valid):
        idx_rows.append({
            "序号": rec["idx"],
            "page": p // per_page + 1,
            "name": rec["name"],
            "MW": None,
            "n_devices": rec["nd"],
            "source": rec["src"],
            "smiles": rec["smiles"],
        })
    df_idx = pd.DataFrame(idx_rows)
    df_idx.to_excel(OUT / "index.xlsx", index=False)

    print(f"\n共 {len(pages)} 页 → {OUT}")
    print(f"索引: {OUT / 'index.xlsx'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

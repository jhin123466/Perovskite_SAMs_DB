"""知识图谱交互式可视化（pyvis 生成 HTML，浏览器直接看）。

## 为什么用 pyvis 而不是 Gephi

Gephi 需要安装桌面软件、导入 CSV、手动调布局。
pyvis 生成单个 HTML 文件，双击就能在浏览器里拖拽、缩放、悬停看详情，
适合快速探索和分享。

## 图的设计

### 展示哪张图？

**不展示完整图**（3,298 节点太密，看不清）。提供两张：

**图 A：分子家族图**（默认）
    节点 = 分子（269 个）
    边 = Tanimoto 相似度 > 0.5（1,867 条）
    颜色 = Louvain 社区（同一家族同色）
    大小 = 器件数（热门分子大）

**图 B：分子-器件二分图**（可选，较大）
    只展开 Top N 分子及其器件，看「哪些器件共享同一批分子」

### 颜色与大小

| 属性 | 映射 |
|---|---|
| 节点颜色 | 社区 ID → 调色板 |
| 节点大小 | 器件数（对数缩放） |
| 边宽 | Tanimoto 相似度（仅图 A） |

### 悬停信息

分子节点显示：名称、器件数、最高/中位 PCE、MW、骨架、社区

## 输出

    07_viz/
    ├── graph_molecules.html       图 A：分子家族（推荐先看这个）
    ├── graph_mol_device.html      图 B：分子-器件二分（Top 80 分子）
    └── viz_notes.md               怎么看这两个图
"""

from __future__ import annotations

import os

import warnings
from pathlib import Path

import pandas as pd

warnings.filterwarnings("ignore")
try:
    from rdkit import RDLogger
    RDLogger.DisableLog("rdApp.*")
except Exception:  # noqa: BLE001
    pass

DB = Path(os.environ.get("SAMSX_DB", r"C:\00_lym\project\AI_lab_project\data\sams_db"))
KG = DB / "05_kg"
AN = DB / "06_analysis"
OUT = DB / "07_viz"

# 社区调色板（20 色循环，色盲友好度较高的组合）
PALETTE = [
    "#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd",
    "#8c564b", "#e377c2", "#7f7f7f", "#bcbd22", "#17becf",
    "#aec7e8", "#ffbb78", "#98df8a", "#ff9896", "#c5b0d5",
    "#c49c94", "#f7b6d2", "#c7c7c7", "#dbdb8d", "#9edae5",
]


def _mol_graph() -> None:
    """图 A：分子家族图（相似度边 + 社区着色）。"""
    from pyvis.network import Network
    import networkx as nx
    from rdkit import Chem
    from rdkit.Chem import AllChem, DataStructs

    mol = pd.read_csv(KG / "nodes_molecules.csv")
    metrics = pd.read_csv(AN / "node_metrics.csv")
    meta = metrics.set_index("mol_id").to_dict("index")

    print(f"分子节点: {len(mol)}")

    # 重算相似度边（0.5 阈值）
    fps, ids = [], []
    for _, r in mol.iterrows():
        m = Chem.MolFromSmiles(str(r["smiles"]))
        if m is None:
            continue
        gen = AllChem.GetMorganGenerator(radius=2, fpSize=2048)
        fps.append(gen.GetFingerprint(m))
        ids.append(r["mol_id"])

    edges = []
    for i in range(len(fps)):
        sims = DataStructs.BulkTanimotoSimilarity(fps[i], fps[i + 1:])
        for j, s in enumerate(sims, start=i + 1):
            if s >= 0.5:
                edges.append((ids[i], ids[j], float(s)))
    print(f"相似度边: {len(edges)}")

    # pyvis 网络
    net = Network(height="900px", width="100%", bgcolor="#ffffff",
                  font_color="#222222", directed=False)
    net.barnes_hut(gravity=-8000, central_gravity=0.3,
                   spring_length=120, spring_strength=0.05, damping=0.09)

    name_map = dict(zip(mol["mol_id"], mol["name"]))
    ndev = dict(zip(mol["mol_id"], mol["n_devices"].fillna(0)))
    pbest = dict(zip(mol["mol_id"], mol["pce_best"]))
    pmed = dict(zip(mol["mol_id"], mol["pce_median"]))
    mw = dict(zip(mol["mol_id"], mol.get("mw", pd.Series(dtype=float))))
    backbone = dict(zip(mol["mol_id"], mol.get("backbone", pd.Series(dtype=str))))

    for mid in ids:
        m = meta.get(mid, {})
        comm = int(m.get("community", -1))
        color = PALETTE[comm % len(PALETTE)] if comm >= 0 else "#cccccc"
        n = float(ndev.get(mid, 0) or 0)
        # 大小：平方根缩放，避免超大节点
        size = 8 + (n ** 0.6) * 3.2
        title = (
            f"<b>{name_map.get(mid, mid)}</b><br>"
            f"器件数: {int(n)}<br>"
            f"最高 PCE: {pbest.get(mid) if pd.notna(pbest.get(mid)) else '—'}<br>"
            f"中位 PCE: {pmed.get(mid) if pd.notna(pmed.get(mid)) else '—'}<br>"
            f"MW: {mw.get(mid) if pd.notna(mw.get(mid)) else '—'}<br>"
            f"骨架: {backbone.get(mid, '') or '—'}<br>"
            f"社区: {comm}"
        )
        net.add_node(
            mid,
            label=str(name_map.get(mid, mid))[:18],
            title=title,
            color=color,
            size=min(size, 60),
            borderWidth=1,
            font={"size": 11, "face": "arial"},
        )

    for a, b, s in edges:
        net.add_edge(a, b, value=s, title=f"Tanimoto {s:.2f}",
                     color={"opacity": 0.22}, width=0.5 + (s - 0.5) * 4)

    out = OUT / "graph_molecules.html"
    net.write_html(str(out), notebook=False, open_browser=False)
    print(f"  → {out.name}  ({len(ids)} 节点 / {len(edges)} 边)")


def _mol_device_graph(top_n: int = 80) -> None:
    """图 B：分子-器件二分图（只展开 Top N 分子）。"""
    from pyvis.network import Network

    mol = pd.read_csv(KG / "nodes_molecules.csv")
    dev = pd.read_csv(KG / "nodes_devices.csv")
    e_md = pd.read_csv(KG / "edges_mol_device.csv")

    top = mol.sort_values("n_devices", ascending=False).head(top_n)
    top_ids = set(top["mol_id"])
    sub = e_md[e_md["mol_id"].isin(top_ids)]
    dev_ids = set(sub["device_id"])
    print(f"图 B: {len(top_ids)} 分子 + {len(dev_ids)} 器件, {len(sub)} 条边")

    net = Network(height="900px", width="100%", bgcolor="#ffffff",
                  font_color="#222222", directed=False)
    net.force_atlas_2based(gravity=-60, central_gravity=0.015,
                           spring_length=90, spring_strength=0.06)

    dev_info = dev.set_index("device_id").to_dict("index")

    for _, r in top.iterrows():
        n = float(r["n_devices"] or 0)
        net.add_node(
            f"m:{r['mol_id']}",
            label=str(r["name"])[:18],
            title=(f"<b>{r['name']}</b><br>器件数: {int(n)}<br>"
                   f"最高 PCE: {r['pce_best']}<br>中位: {r['pce_median']}"),
            color="#d62728",
            size=10 + (n ** 0.55) * 3.5,
            shape="dot",
            font={"size": 12, "face": "arial", "color": "#8b0000"},
        )

    for did in dev_ids:
        d = dev_info.get(did, {})
        pce = d.get("pce")
        net.add_node(
            f"d:{did}",
            label="",
            title=(f"PCE {pce}<br>VOC {d.get('voc')} JSC {d.get('jsc')} "
                   f"FF {d.get('ff')}<br>{d.get('arch')}<br>{d.get('stack_text') or ''}"),
            color="#1f77b4",
            size=4,
            shape="dot",
        )

    for _, r in sub.iterrows():
        net.add_edge(f"m:{r['mol_id']}", f"d:{r['device_id']}",
                     value=1, color={"opacity": 0.15}, width=0.4)

    out = OUT / "graph_mol_device.html"
    net.write_html(str(out), notebook=False, open_browser=False)
    print(f"  → {out.name}")


def _write_notes() -> None:
    notes = """# 知识图谱可视化 · 怎么看

## 两个图

| 文件 | 内容 | 用途 |
|---|---|---|
| **graph_molecules.html** | 269 个分子 + 1,867 条相似度边 | 看分子家族结构（推荐先看） |
| graph_mol_device.html | Top 80 分子 + 它们的器件 | 看哪些器件共享同一批分子 |

## 操作

- **拖拽**：鼠标左键按住节点拖动
- **缩放**：滚轮
- **悬停**：显示详细信息（器件数、PCE、MW、骨架、社区）
- **点击节点**：高亮相邻节点

## 图 A 的解读

**节点大小** = 器件数（越大表示这个分子在文献中出现越多）。
`Me-4PACz`、`2PACz`、`MeO-2PACz` 会是最大的几个。

**颜色** = Louvain 社区（同一颜色 = 结构相似的分子家族）。
56 个社区，主要的有：

| 社区 | 分子数 | 器件 | 中位 PCE | 特征 |
|---|---|---|---|---|
| 1 | 45 | 1,448 | 25.13% | PACz 主力家族（含 Me-4PACz） |
| 0 | 47 | 464 | 24.93% | 咔唑扩展系（4PACz / 4PADCB） |
| 2 | 41 | 229 | 24.96% | MeO-Ph / SAM 编号系 |
| 3 | 35 | 151 | 22.40% | 噻吩 BT/PA 系 |

**边的粗细** = Tanimoto 相似度（0.5–1.0）。越粗越像。

## 图 B 的解读

红色大节点 = 分子；蓝色小节点 = 器件。
一个蓝色节点连多个红色节点 = **复合 SAM 器件**（该器件用了多个分子）。

## 注意

- 图很密是正常的（1,867 条边）。**先缩放到最大，再慢慢展开局部**
- 想看某个分子：浏览器 Ctrl+F 搜不到 canvas 内容，直接悬停找，或用图 B
- 若浏览器卡顿，用 Chrome / Edge（Safari 对 canvas 支持较弱）
"""
    (OUT / "viz_notes.md").write_text(notes, encoding="utf-8")
    print(f"  → viz_notes.md")


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    print("生成图 A：分子家族图...")
    _mol_graph()
    print("\n生成图 B：分子-器件二分图...")
    _mol_device_graph()
    print("\n写说明...")
    _write_notes()
    print(f"\n输出目录: {OUT}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

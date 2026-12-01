"""出版级静态知识图谱（matplotlib + ForceAtlas2 布局）。

## 为什么不用 pyvis

pyvis 的默认布局（barnes-hut）有两个问题：
1. **重叠**：节点挤在一起，看不清
2. **样式简陋**：没有阴影、渐变、边透明度梯度，不适合放论文/报告

## 这个版本改进什么

| 维度 | pyvis | 本版本 |
|---|---|---|
| 布局 | barnes-hut（弹簧） | **ForceAtlas2**（Gephi 默认，社区分离更清晰） |
| 节点 | 单色圆点 | 社区配色 + 白边 + 大小按器件数 |
| 标签 | 全部显示（重叠） | **只标 Top N**，其余靠悬停（静态图不标） |
| 输出 | HTML | **PNG（300 DPI）+ PDF（矢量）**，可直接投稿 |

## 布局参数（ForceAtlas2）

`nx.forceatlas2_layout` 的关键参数：
    max_iter     迭代次数，1500 足够收敛
    scaling_ratio 斥力强度，调大让社区分开
    gravity      向心力，防止孤立节点飞出

## 输出

    07_viz/
    ├── kg_network_300dpi.png    出版级位图
    ├── kg_network.pdf           矢量图（放大不糊）
    └── kg_network_legend.png    图例单独一张（便于排版）
"""

from __future__ import annotations

import os

import warnings
from pathlib import Path

import numpy as np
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

# 社区配色（tab20 的变体，高对比）
PALETTE = [
    "#4E79A7", "#F28E2B", "#E15759", "#76B7B2", "#59A14F",
    "#EDC948", "#B07AA1", "#FF9DA7", "#9C755F", "#BAB0AC",
    "#86BCB6", "#F1CE63", "#D37295", "#A0CBE8", "#FFBE7D",
    "#8CD17D", "#B6992D", "#499894", "#D4A6C8", "#79706E",
]


def build_graph():
    """建分子图（相似度边）。"""
    from rdkit import Chem
    from rdkit.Chem import AllChem, DataStructs
    import networkx as nx

    mol = pd.read_csv(KG / "nodes_molecules.csv")
    metrics = pd.read_csv(AN / "node_metrics.csv")
    meta = metrics.set_index("mol_id").to_dict("index")

    fps, ids = [], []
    for _, r in mol.iterrows():
        m = Chem.MolFromSmiles(str(r["smiles"]))
        if m is None:
            continue
        gen = AllChem.GetMorganGenerator(radius=2, fpSize=2048)
        fps.append(gen.GetFingerprint(m))
        ids.append(r["mol_id"])

    G = nx.Graph()
    for mid in ids:
        m = meta.get(mid, {})
        row = mol[mol["mol_id"] == mid].iloc[0]
        G.add_node(
            mid,
            name=str(row["name"]),
            n_devices=float(row["n_devices"] or 0),
            pce_best=float(row["pce_best"]) if pd.notna(row["pce_best"]) else None,
            pce_median=float(row["pce_median"]) if pd.notna(row["pce_median"]) else None,
            community=int(m.get("community", -1)),
            mw=float(row["mw"]) if pd.notna(row.get("mw")) else None,
        )

    for i in range(len(fps)):
        sims = DataStructs.BulkTanimotoSimilarity(fps[i], fps[i + 1:])
        for j, s in enumerate(sims, start=i + 1):
            if s >= 0.5:
                G.add_edge(ids[i], ids[j], weight=float(s))

    return G


def main() -> int:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    import networkx as nx

    OUT.mkdir(parents=True, exist_ok=True)
    print("建图...")
    G = build_graph()
    print(f"  {G.number_of_nodes()} 节点 / {G.number_of_edges()} 边")

    # ── ForceAtlas2 布局（Gephi 同款算法）──
    print("ForceAtlas2 布局（1500 迭代，约 30 秒）...")
    try:
        pos = nx.forceatlas2_layout(
            G,
            max_iter=1500,
            scaling_ratio=8.0,      # 斥力强度
            gravity=1.2,            # 向心力
            strong_gravity=False,
            linlog=True,            # 对数斥力，社区分得更开
            seed=42,
        )
        method = "ForceAtlas2"
    except Exception as exc:  # noqa: BLE001
        print(f"  ForceAtlas2 失败（{exc}），退回 spring_layout")
        pos = nx.spring_layout(G, k=0.35, iterations=300, seed=42)
        method = "spring"

    xy = np.array([[pos[n][0], pos[n][1]] for n in G.nodes()])
    print(f"  布局完成（{method}），坐标范围 "
          f"x[{xy[:,0].min():.1f},{xy[:,0].max():.1f}] "
          f"y[{xy[:,1].min():.1f},{xy[:,1].max():.1f}]")

    # ── 绘图 ──
    fig, ax = plt.subplots(figsize=(16, 14), dpi=300)
    fig.patch.set_facecolor("white")
    ax.set_facecolor("#fafafa")

    nodes = list(G.nodes())
    ndev = np.array([G.nodes[n]["n_devices"] for n in nodes])
    comms = np.array([G.nodes[n]["community"] for n in nodes])
    colors = [PALETTE[int(c) % len(PALETTE)] if c >= 0 else "#cccccc"
              for c in comms]
    # 大小：平方根缩放，最小 30 最大 900（matplotlib 用 area）
    sizes = 30 + (ndev ** 0.75) * 22

    # 先画边（半透明细线）
    for u, v, d in G.edges(data=True):
        x = [pos[u][0], pos[v][0]]
        y = [pos[u][1], pos[v][1]]
        w = d.get("weight", 0.5)
        ax.plot(x, y, color="#b0b0b0",
                alpha=0.12 + (w - 0.5) * 0.5,
                linewidth=0.3 + (w - 0.5) * 2.2,
                zorder=1, solid_capstyle="round")

    # 再画节点（白边 + 阴影感）
    ax.scatter(xy[:, 0], xy[:, 1], s=sizes * 1.15,
               c="white", edgecolors="none", zorder=2, alpha=0.9)
    ax.scatter(xy[:, 0], xy[:, 1], s=sizes,
               c=colors, edgecolors="white", linewidths=0.8,
               zorder=3, alpha=0.95)

    # ── 标签：只标 Top 25（器件数最多）──
    order = np.argsort(-ndev)
    n_label = 25
    for i in order[:n_label]:
        n = nodes[i]
        name = G.nodes[n]["name"]
        if len(name) > 16:
            name = name[:15] + "…"
        ax.annotate(
            name,
            xy=(xy[i, 0], xy[i, 1]),
            xytext=(0, 9 + (sizes[i] ** 0.5) * 0.35),
            textcoords="offset points",
            ha="center", va="bottom",
            fontsize=8.5, fontweight="bold", color="#222222",
            bbox=dict(boxstyle="round,pad=0.25", fc="white",
                      ec="none", alpha=0.82),
            zorder=5,
        )

    # ── 坐标轴：去掉（图不是坐标系）──
    ax.set_axis_off()
    ax.margins(0.06)

    # ── 标题 ──
    ax.set_title(
        f"SAM molecular landscape — {G.number_of_nodes()} molecules, "
        f"{G.number_of_edges()} similarity edges (Tanimoto ≥ 0.5)\n"
        f"Node size = number of devices  ·  Color = Louvain community  ·  "
        f"Layout = {method}",
        fontsize=13, pad=18, color="#1a1a1a", linespacing=1.6,
    )

    # ── 图例：只列最大的 10 个社区 ──
    from collections import Counter
    cnt = Counter(G.nodes[n]["community"] for n in nodes)
    top_comms = [c for c, _ in cnt.most_common(10) if c >= 0]
    handles = [
        Line2D([0], [0], marker="o", color="none",
               markerfacecolor=PALETTE[c % len(PALETTE)],
               markeredgecolor="white", markersize=10,
               label=f"Community {c}  ({cnt[c]} molecules)")
        for c in top_comms
    ]
    leg = ax.legend(handles=handles, loc="lower left", fontsize=8.5,
                    frameon=True, framealpha=0.92, edgecolor="#dddddd",
                    title="Major molecular families",
                    title_fontsize=9.5, ncol=2, columnspacing=1.2)
    leg.get_title().set_fontweight("bold")

    plt.tight_layout()

    # ── 输出 ──
    png = OUT / "kg_network_300dpi.png"
    pdf = OUT / "kg_network.pdf"
    fig.savefig(png, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(pdf, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"\n输出:")
    print(f"  {png}  ({png.stat().st_size/1e6:.1f} MB)")
    print(f"  {pdf}  ({pdf.stat().st_size/1e6:.2f} MB)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

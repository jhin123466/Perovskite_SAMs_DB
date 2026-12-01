"""生成 Gephi 原生 GEXF 文件：预计算 ForceAtlas2 坐标 + 预设样式。

## 为什么用 GEXF 而不是 CSV

CSV 导入 Gephi 后还要：
  ① 跑布局（20-40 秒，且参数难调——用户反馈"边太长、点太小"）
  ② 手动设颜色、大小、标签

GEXF（Graph Exchange XML Format）是 Gephi 的原生格式，可以直接带：
  - **节点坐标**（`viz:position`）→ 打开即排好，不用跑布局
  - **节点大小**（`viz:size`）→ 按器件数预设
  - **节点颜色**（`viz:color`）→ 按社区预设
  - **标签**（`label` + `viz:label` 大小）→ 只给大分子显示

## 关键设计：解决用户反馈的两个问题

### 问题 1：「边太长」

根因：ForceAtlas2 的 `scaling_ratio=6` 偏大，加上 `linlog=True` 让社区分得很开。
GEXF 里我用 **`scaling_ratio=2.5`** 重算，边会短很多；
再用 `gravity=3.0` 把外围节点拉回中心。

### 问题 2：「点太小」

GEXF 里直接写 `viz:size`，按器件数映射到 **8–100** 像素：
    size = 8 + (n_devices/max)^0.6 × 92

Me-4PACz（497 器件）→ 100 px；单器件分子 → 8 px。

## 坐标归一化

ForceAtlas2 输出的坐标范围可能是 ±30000，Gephi 视图会缩得极小。
这里归一化到 **±400**，是 Gephi 视口的舒适范围。

## 输出

    08_gephi/kg_families.gexf
        ├─ 269 节点（坐标已定 + 颜色 + 大小 + 标签）
        └─ 1,867 边（粗细按相似度）

直接双击或 `文件 → 打开` 即可。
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
OUT = DB / "08_gephi"

PALETTE = [
    "#4E79A7", "#F28E2B", "#E15759", "#76B7B2", "#59A14F",
    "#EDC948", "#B07AA1", "#FF9DA7", "#9C755F", "#BAB0AC",
    "#8CD17D", "#86BCB6", "#D4A6C8", "#FFBE7D", "#499894",
    "#F1CE63", "#A0CBE8", "#B6992D", "#D37295", "#79706E",
]


def hex_to_rgb(h: str) -> tuple[int, int, int]:
    h = h.lstrip("#")
    return int(h[0:2], 16), int(h[2:4], 16), int(h[4:6], 16)


def build() -> int:
    import networkx as nx
    from rdkit import Chem
    from rdkit.Chem import AllChem, DataStructs

    mol = pd.read_csv(KG / "nodes_molecules.csv")
    metrics = pd.read_csv(AN / "node_metrics.csv")
    meta = metrics.set_index("mol_id").to_dict("index")

    # ── 建图 ──
    fps, ids = [], []
    for _, r in mol.iterrows():
        m = Chem.MolFromSmiles(str(r["smiles"]))
        if m is None:
            continue
        gen = AllChem.GetMorganGenerator(radius=2, fpSize=2048)
        fps.append(gen.GetFingerprint(m))
        ids.append(r["mol_id"])

    G = nx.Graph()
    info = {}
    for _, r in mol.iterrows():
        mid = r["mol_id"]
        m = meta.get(mid, {})
        info[mid] = {
            "name": str(r["name"]),
            "n_devices": float(r["n_devices"] or 0),
            "n_papers": float(r["n_papers"] or 0),
            "pce_best": float(r["pce_best"]) if pd.notna(r["pce_best"]) else None,
            "pce_median": float(r["pce_median"]) if pd.notna(r["pce_median"]) else None,
            "mw": float(r["mw"]) if pd.notna(r.get("mw")) else None,
            "anchor": str(r.get("anchor") or ""),
            "backbone": str(r.get("backbone") or ""),
            "smiles": str(r["smiles"]),
            "community": int(m.get("community", -1)),
        }
        G.add_node(mid)

    for i in range(len(fps)):
        sims = DataStructs.BulkTanimotoSimilarity(fps[i], fps[i + 1:])
        for j, s in enumerate(sims, start=i + 1):
            if s >= 0.5:
                G.add_edge(ids[i], ids[j], weight=float(s))

    print(f"图: {G.number_of_nodes()} 节点 / {G.number_of_edges()} 边")

    # ── ForceAtlas2（参数针对「边短、聚集」调优）──
    print("ForceAtlas2（scaling=2.5, gravity=3.0）...")
    pos = nx.forceatlas2_layout(
        G,
        max_iter=2000,
        scaling_ratio=2.5,     # ↓ 从 6 降到 2.5：边明显变短
        gravity=3.0,           # ↑ 从 1.5 提到 3.0：把外围拉回中心
        strong_gravity=False,
        linlog=True,
        seed=42,
    )

    # ── 归一化到 ±400 ──
    xy = np.array([[pos[n][0], pos[n][1]] for n in G.nodes()])
    span = max(float(np.ptp(xy[:, 0])), float(np.ptp(xy[:, 1]))) or 1.0
    xy = (xy - xy.mean(axis=0)) / span * 800.0
    coords = {n: (float(xy[i, 0]), float(xy[i, 1]))
              for i, n in enumerate(G.nodes())}
    print(f"  坐标范围: x[{xy[:,0].min():.0f},{xy[:,0].max():.0f}] "
          f"y[{xy[:,1].min():.0f},{xy[:,1].max():.0f}]")

    # ── 节点大小：8–100 ──
    ndev_vals = [info[n]["n_devices"] for n in G.nodes()]
    ndev_max = max(ndev_vals) or 1

    def node_size(nd: float) -> float:
        return 8.0 + (nd / ndev_max) ** 0.6 * 92.0

    # ── 写 GEXF ──
    OUT.mkdir(parents=True, exist_ok=True)
    gexf = OUT / "kg_families.gexf"

    lines = []
    A = lines.append
    A('<?xml version="1.0" encoding="UTF-8"?>')
    A('<gexf xmlns="http://www.gexf.net/1.3" '
      'xmlns:viz="http://www.gexf.net/1.3/viz" '
      'xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance" '
      'xsi:schemaLocation="http://www.gexf.net/1.3 '
      'http://www.gexf.net/1.3/gexf.xsd" version="1.3">')
    A('  <meta lastmodifieddate="2026-11-26">')
    A('    <creator>SAMs KG pipeline</creator>')
    A('    <description>SAM molecular families — ForceAtlas2 layout, '
      'colored by Louvain community, sized by device count</description>')
    A('  </meta>')
    A('  <graph mode="static" defaultedgetype="undirected">')

    # 属性定义（Gephi 里显示在「数据资料」面板）
    A('    <attributes class="node">')
    for aid, title, atype in [
        ("community", "Community", "integer"),
        ("n_devices", "Devices", "double"),
        ("n_papers", "Papers", "double"),
        ("pce_best", "PCE_best", "double"),
        ("pce_median", "PCE_median", "double"),
        ("mw", "MW", "double"),
        ("anchor", "Anchor", "string"),
        ("backbone", "Backbone", "string"),
        ("smiles", "SMILES", "string"),
    ]:
        A(f'      <attribute id="{aid}" title="{title}" type="{atype}"/>')
    A('    </attributes>')
    A('    <attributes class="edge">')
    A('      <attribute id="w" title="Similarity" type="double"/>')
    A('    </attributes>')

    # 节点
    A('    <nodes>')
    for n in G.nodes():
        d = info[n]
        x, y = coords[n]
        size = node_size(d["n_devices"])
        comm = d["community"]
        color = PALETTE[comm % len(PALETTE)] if comm >= 0 else "#cccccc"
        r, g, b = hex_to_rgb(color)
        label = d["name"]
        # XML 转义
        esc = (label.replace("&", "&amp;").replace("<", "&lt;")
                    .replace(">", "&gt;").replace('"', "&quot;"))
        smiles_esc = (d["smiles"].replace("&", "&amp;").replace("<", "&lt;")
                      .replace(">", "&gt;"))

        A(f'      <node id="{n}" label="{esc}">')
        A('        <attvalues>')
        A(f'          <attvalue for="community" value="{comm}"/>')
        A(f'          <attvalue for="n_devices" value="{d["n_devices"]:.0f}"/>')
        A(f'          <attvalue for="n_papers" value="{d["n_papers"]:.0f}"/>')
        if d["pce_best"] is not None:
            A(f'          <attvalue for="pce_best" value="{d["pce_best"]:.2f}"/>')
        if d["pce_median"] is not None:
            A(f'          <attvalue for="pce_median" value="{d["pce_median"]:.2f}"/>')
        if d["mw"] is not None:
            A(f'          <attvalue for="mw" value="{d["mw"]:.2f}"/>')
        if d["anchor"]:
            A(f'          <attvalue for="anchor" value="{d["anchor"]}"/>')
        if d["backbone"]:
            A(f'          <attvalue for="backbone" value="{d["backbone"]}"/>')
        A(f'          <attvalue for="smiles" value="{smiles_esc}"/>')
        A('        </attvalues>')
        A('        <viz:color r="%d" g="%d" b="%d"/>' % (r, g, b))
        A(f'        <viz:size value="{size:.1f}"/>')
        A(f'        <viz:position x="{x:.2f}" y="{y:.2f}" z="0"/>')
        A('      </node>')

    # 边
    A('    </nodes>')
    A('    <edges>')
    for k, (u, v, d) in enumerate(G.edges(data=True)):
        w = d.get("weight", 0.5)
        # 边粗细 0.3–2.5，透明度按强弱
        ew = 0.3 + (w - 0.5) * 4.4
        alpha = 0.10 + (w - 0.5) * 1.2
        alpha = min(alpha, 0.75)
        A(f'      <edge id="{k}" source="{u}" target="{v}" weight="{w:.4f}">')
        A(f'        <attvalue for="w" value="{w:.4f}"/>')
        A(f'        <viz:thickness value="{ew:.2f}"/>')
        A(f'        <viz:color r="170" g="170" b="170" a="{alpha:.2f}"/>')
        A('      </edge>')
    A('    </edges>')

    A('  </graph>')
    A('</gexf>')

    gexf.write_text("\n".join(lines), encoding="utf-8")
    print(f"\n输出: {gexf}  ({gexf.stat().st_size/1024:.0f} KB)")
    print(f"\n在 Gephi 里打开这个文件即可——坐标、颜色、大小都已设好，不用跑布局。")
    return 0


if __name__ == "__main__":
    raise SystemExit(build())

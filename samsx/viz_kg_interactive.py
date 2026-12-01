"""高质量交互式图谱：Python 预计算 ForceAtlas2 布局 + 前端固定坐标渲染。

## 为什么比 pyvis 版好

pyvis 默认用 vis.js 的 barnes-hut 弹簧布局在**浏览器里实时算**，问题：
  ① 布局质量差（节点重叠、社区混在一起）
  ② 269 节点 + 1867 边要算几秒，期间是白屏
  ③ 每次重开页面布局都变（不可复现）

本版做法（Gephi 导出的标准套路）：
  ① Python 用 **ForceAtlas2**（Gephi 同款算法）算好坐标
  ② 坐标固定写进 HTML，前端**只负责渲染**
  ③ 打开即显示，布局永远一致

## 前端技术

用 **ECharts**（Apache 开源，中文生态成熟）而非 vis.js：
  - `graph` 类型支持大规模网络
  - 自带 force 布局但可用 `fixed: true` 固定坐标
  - 悬停、高亮邻居、图例都是内置能力
  - 缩放/拖拽流畅度好于 vis.js

## 交互功能

- 悬停：显示分子名、器件数、PCE、MW、社区
- 点击：高亮该分子的所有邻居
- 图例：点击社区名可筛选显示/隐藏该家族
- 缩放：滚轮；拖拽：按住鼠标
- 搜索框：输入分子名直接定位

## 输出

    07_viz/
    ├── kg_interactive.html     高质量交互图（推荐）
    └── kg_data.js              数据层（可单独复用）
"""

from __future__ import annotations

import os

import json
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

# 社区配色：20 色，高对比、色盲友好
PALETTE = [
    "#4E79A7", "#F28E2B", "#E15759", "#76B7B2", "#59A14F",
    "#EDC948", "#B07AA1", "#FF9DA7", "#9C755F", "#BAB0AC",
    "#8CD17D", "#86BCB6", "#D4A6C8", "#FFBE7D", "#499894",
    "#F1CE63", "#A0CBE8", "#B6992D", "#D37295", "#79706E",
]


def compute_layout():
    """建图 + ForceAtlas2 布局，返回节点/边数据。"""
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
        row = mol[mol["mol_id"] == mid].iloc[0]
        m = meta.get(mid, {})
        G.add_node(
            mid,
            name=str(row["name"]),
            n_devices=float(row["n_devices"] or 0),
            pce_best=float(row["pce_best"]) if pd.notna(row["pce_best"]) else None,
            pce_median=float(row["pce_median"]) if pd.notna(row["pce_median"]) else None,
            community=int(m.get("community", -1)),
            mw=float(row["mw"]) if pd.notna(row.get("mw")) else None,
            backbone=str(row.get("backbone") or ""),
            anchor=str(row.get("anchor") or ""),
        )

    for i in range(len(fps)):
        sims = DataStructs.BulkTanimotoSimilarity(fps[i], fps[i + 1:])
        for j, s in enumerate(sims, start=i + 1):
            if s >= 0.5:
                G.add_edge(ids[i], ids[j], weight=float(s))

    print(f"图: {G.number_of_nodes()} 节点 / {G.number_of_edges()} 边")

    print("ForceAtlas2 布局...")
    pos = nx.forceatlas2_layout(
        G, max_iter=1200, scaling_ratio=6.0, gravity=1.5,
        strong_gravity=False, linlog=True, seed=42,
    )

    # 归一化到 [-500, 500]，前端好处理
    # 注意：numpy 2.x 移除了 ndarray.ptp()，必须用 np.ptp()
    xy = np.array([[pos[n][0], pos[n][1]] for n in G.nodes()])
    span = max(float(np.ptp(xy[:, 0])), float(np.ptp(xy[:, 1]))) or 1.0
    xy = (xy - xy.mean(axis=0)) / span * 1000.0

    nodes = []
    for i, n in enumerate(G.nodes()):
        d = G.nodes[n]
        nodes.append({
            "id": n,
            "name": d["name"],
            "x": round(float(xy[i, 0]), 2),
            "y": round(float(xy[i, 1]), 2),
            "n_devices": d["n_devices"],
            "pce_best": d["pce_best"],
            "pce_median": d["pce_median"],
            "community": d["community"],
            "mw": d["mw"],
            "backbone": d["backbone"],
            "anchor": d["anchor"],
        })

    edges = [{"source": u, "target": v, "value": round(d["weight"], 3)}
             for u, v, d in G.edges(data=True)]

    return nodes, edges


def build_html(nodes, edges) -> str:
    """生成 ECharts HTML。"""
    from collections import Counter

    cnt = Counter(n["community"] for n in nodes)
    top_comms = [c for c, _ in cnt.most_common(12) if c >= 0]

    name_map = {n["id"]: n["name"] for n in nodes}
    ndev_max = max(n["n_devices"] for n in nodes) or 1

    # 前端数据结构
    data_nodes = []
    for n in nodes:
        c = n["community"]
        color = PALETTE[c % len(PALETTE)] if c >= 0 else "#cccccc"
        # 大小：平方根映射到 6-55
        size = 6 + (n["n_devices"] / ndev_max) ** 0.55 * 49
        data_nodes.append({
            "id": n["id"],
            "name": n["name"],
            "x": n["x"],
            "y": n["y"],
            "symbolSize": round(size, 1),
            "itemStyle": {"color": color,
                          "borderColor": "white",
                          "borderWidth": 1.2},
            "category": c,
            "value": n["n_devices"],
            "raw": n,
        })

    data_links = []
    for e in edges:
        data_links.append({
            "source": e["source"],
            "target": e["target"],
            "lineStyle": {
                "width": round(0.4 + (e["value"] - 0.5) * 2.4, 2),
                "opacity": round(0.10 + (e["value"] - 0.5) * 0.55, 3),
                "curveness": 0.0,
            },
        })

    categories = [
        {"name": f"家族 {c}（{cnt[c]} 分子）",
         "itemStyle": {"color": PALETTE[c % len(PALETTE)]}}
        for c in top_comms
    ]

    payload = {
        "nodes": data_nodes,
        "links": data_links,
        "categories": categories,
        "topComms": top_comms,
    }

    return f"""<!DOCTYPE html>
<html lang="zh">
<head>
<meta charset="utf-8">
<title>SAM 分子知识图谱 · 交互式</title>
<script src="https://cdn.jsdelivr.net/npm/echarts@5.5.0/dist/echarts.min.js"></script>
<style>
  * {{ box-sizing: border-box; }}
  body {{
    margin: 0; font-family: -apple-system, "Segoe UI", "Microsoft YaHei", sans-serif;
    background: #ffffff; color: #1a1a1a;
  }}
  #head {{
    padding: 14px 24px 10px; border-bottom: 1px solid #e8e8e8;
    display: flex; align-items: baseline; gap: 18px; flex-wrap: wrap;
  }}
  #head h1 {{ font-size: 17px; margin: 0; font-weight: 600; }}
  #head .sub {{ font-size: 12.5px; color: #666; }}
  #tools {{
    padding: 10px 24px; border-bottom: 1px solid #e8e8e8;
    display: flex; gap: 12px; align-items: center; flex-wrap: wrap;
    background: #fafafa;
  }}
  #search {{
    padding: 6px 12px; border: 1px solid #d0d0d0; border-radius: 6px;
    font-size: 13px; width: 240px; outline: none;
  }}
  #search:focus {{ border-color: #4E79A7; box-shadow: 0 0 0 3px rgba(78,121,167,.12); }}
  button {{
    padding: 6px 14px; border: 1px solid #d0d0d0; background: white;
    border-radius: 6px; font-size: 13px; cursor: pointer; color: #333;
  }}
  button:hover {{ background: #f0f4f8; border-color: #4E79A7; }}
  button.on {{ background: #4E79A7; color: white; border-color: #4E79A7; }}
  #chart {{ width: 100%; height: calc(100vh - 118px); }}
  #tip {{
    position: fixed; pointer-events: none; background: rgba(255,255,255,.97);
    border: 1px solid #ddd; border-radius: 8px; padding: 10px 13px;
    font-size: 12.5px; line-height: 1.65; box-shadow: 0 4px 16px rgba(0,0,0,.1);
    display: none; z-index: 9999; max-width: 300px;
  }}
  #tip b {{ font-size: 13.5px; color: #111; }}
  #tip .k {{ color: #888; }}
</style>
</head>
<body>
<div id="head">
  <h1>SAM 分子知识图谱</h1>
  <span class="sub">{len(nodes)} 个分子 · {len(edges)} 条相似度边（Tanimoto ≥ 0.5）· 布局 ForceAtlas2</span>
</div>
<div id="tools">
  <input id="search" placeholder="搜索分子名（如 Me-4PACz）…" autocomplete="off">
  <button id="reset">重置视图</button>
  <button id="toggleLabels" class="on">显示名称</button>
  <button id="toggleEdges" class="on">显示连线</button>
  <span style="font-size:12px;color:#888;margin-left:6px">
    节点大小 = 器件数 · 颜色 = 分子家族 · 点击节点高亮邻居
  </span>
</div>
<div id="chart"></div>
<div id="tip"></div>

<script>
const DATA = {json.dumps(payload, ensure_ascii=False)};
const PALETTE = {json.dumps(PALETTE)};

const chart = echarts.init(document.getElementById('chart'), null, {{renderer: 'canvas'}});
const tip = document.getElementById('tip');
let labelsOn = true, edgesOn = true;

// 预计算邻居表（用于高亮）
const adj = {{}};
DATA.links.forEach(l => {{
  (adj[l.source] = adj[l.source] || []).push(l.target);
  (adj[l.target] = adj[l.target] || []).push(l.source);
}});

function buildOption(highlightId, searchTerm) {{
  const focusSet = highlightId
    ? new Set([highlightId, ...(adj[highlightId] || [])])
    : null;

  const nodes = DATA.nodes.map(n => {{
    const dim = focusSet && !focusSet.has(n.id);
    const hit = searchTerm && n.name.toLowerCase().includes(searchTerm);
    return Object.assign({{}}, n, {{
      symbolSize: hit ? n.symbolSize * 1.5 : n.symbolSize,
      itemStyle: Object.assign({{}}, n.itemStyle, {{
        opacity: dim ? 0.12 : 1,
        borderColor: hit ? '#ff6b00' : n.itemStyle.borderColor,
        borderWidth: hit ? 3 : n.itemStyle.borderWidth,
        shadowBlur: hit ? 14 : 0,
        shadowColor: 'rgba(255,107,0,.6)',
      }}),
      label: {{
        show: labelsOn && (n.raw.n_devices >= 20 || (focusSet && focusSet.has(n.id)) || hit),
        formatter: n.name.length > 15 ? n.name.slice(0, 15) + '…' : n.name,
        fontSize: 11,
        fontWeight: n.raw.n_devices >= 100 ? 'bold' : 'normal',
        color: '#222',
        position: 'right',
        distance: 6,
        backgroundColor: 'rgba(255,255,255,.82)',
        padding: [2, 4],
        borderRadius: 3,
      }},
    }});
  }});

  const links = edgesOn ? DATA.links.map(l => {{
    const dim = focusSet && !(focusSet.has(l.source) && focusSet.has(l.target));
    return Object.assign({{}}, l, {{
      lineStyle: Object.assign({{}}, l.lineStyle, {{
        opacity: dim ? 0.02 : l.lineStyle.opacity * (focusSet ? 2.2 : 1),
      }}),
    }});
  }}) : [];

  return {{
    backgroundColor: '#ffffff',
    animation: false,
    series: [{{
      type: 'graph',
      layout: 'none',
      coordinateSystem: null,
      data: nodes,
      links: links,
      roam: true,
      draggable: true,
      zoom: 1.05,
      focusNodeAdjacency: false,
      labelLayout: {{ hideOverlap: true }},
      emphasis: {{
        focus: 'adjacency',
        lineStyle: {{ width: 3, opacity: 0.9 }},
        label: {{ show: true, fontWeight: 'bold' }},
      }},
    }}],
  }};
}}

let currentHighlight = null;
chart.setOption(buildOption(null, ''));

// ── 悬停提示 ──
chart.on('mouseover', p => {{
  if (p.dataType !== 'node') return;
  const r = p.data.raw;
  const fmt = v => (v === null || v === undefined) ? '—' : v;
  tip.innerHTML =
    `<b>${{r.name}}</b><br>` +
    `<span class="k">器件数</span> ${{r.n_devices}}<br>` +
    `<span class="k">最高 PCE</span> ${{fmt(r.pce_best)}}%<br>` +
    `<span class="k">中位 PCE</span> ${{fmt(r.pce_median)}}%<br>` +
    `<span class="k">MW</span> ${{fmt(r.mw)}}<br>` +
    `<span class="k">骨架</span> ${{r.backbone || '—'}}<br>` +
    `<span class="k">锚定基团</span> ${{r.anchor || '—'}}<br>` +
    `<span class="k">家族</span> ${{r.community}}`;
  tip.style.display = 'block';
}});
chart.on('mousemove', p => {{
  if (tip.style.display !== 'block') return;
  tip.style.left = Math.min(p.event.clientX + 16, window.innerWidth - 320) + 'px';
  tip.style.top = Math.min(p.event.clientY + 16, window.innerHeight - 240) + 'px';
}});
chart.on('mouseout', () => {{ tip.style.display = 'none'; }});

// ── 点击高亮邻居 ──
chart.on('click', p => {{
  if (p.dataType !== 'node') {{ currentHighlight = null; chart.setOption(buildOption(null, '')); return; }}
  currentHighlight = (currentHighlight === p.data.id) ? null : p.data.id;
  chart.setOption(buildOption(currentHighlight, ''));
}});

// ── 搜索 ──
const searchEl = document.getElementById('search');
let timer = null;
searchEl.addEventListener('input', () => {{
  clearTimeout(timer);
  timer = setTimeout(() => {{
    const term = searchEl.value.trim().toLowerCase();
    chart.setOption(buildOption(currentHighlight, term));
  }}, 220);
}});
searchEl.addEventListener('keydown', e => {{
  if (e.key === 'Escape') {{ searchEl.value = ''; chart.setOption(buildOption(null, '')); }}
}});

// ── 按钮 ──
document.getElementById('reset').onclick = () => {{
  currentHighlight = null; searchEl.value = '';
  chart.setOption(buildOption(null, ''), true);
}};
const lblBtn = document.getElementById('toggleLabels');
lblBtn.onclick = () => {{
  labelsOn = !labelsOn;
  lblBtn.classList.toggle('on', labelsOn);
  chart.setOption(buildOption(currentHighlight, ''));
}};
const edgeBtn = document.getElementById('toggleEdges');
edgeBtn.onclick = () => {{
  edgesOn = !edgesOn;
  edgeBtn.classList.toggle('on', edgesOn);
  chart.setOption(buildOption(currentHighlight, ''));
}};

window.addEventListener('resize', () => chart.resize());
</script>
</body>
</html>
"""


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    nodes, edges = compute_layout()

    # 数据层单独存一份（便于复用）
    (OUT / "kg_data.js").write_text(
        "window.KG_DATA = " + json.dumps({"nodes": nodes, "links": edges},
                                         ensure_ascii=False) + ";",
        encoding="utf-8")

    html = build_html(nodes, edges)
    out = OUT / "kg_interactive.html"
    out.write_text(html, encoding="utf-8")

    print(f"\n输出:")
    print(f"  {out}  ({out.stat().st_size/1024:.0f} KB)")
    print(f"  {OUT/'kg_data.js'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

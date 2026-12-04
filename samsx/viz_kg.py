"""知识图谱可视化：一张图，三种输出。

## 三种输出各自的用途

| 输出 | 文件 | 用途 |
|---|---|---|
| `static` | `kg_network_300dpi.png` + `kg_network.pdf` | 投稿/报告用图（300 DPI 位图 + 矢量） |
| `interactive` | `kg_interactive.html` + `kg_data.js` | 浏览器里探索：悬停、搜索、点节点高亮邻居 |
| `pyvis` | `graph_molecules.html` + `graph_mol_device.html` | 免依赖的 vis.js 版；图 B 是分子-器件二分图 |

三种输出共用同一张图（`load_graph`：分子节点 + Tanimoto ≥ 0.5 相似度边）
和同一个布局（`layout`：ForceAtlas2，Gephi 同款算法），所以三张图长得一样。

## 为什么布局在 Python 里算

pyvis 默认让 vis.js 在浏览器里实时跑 barnes-hut 弹簧布局，问题有三个：
① 节点重叠、社区混在一起；② 269 节点 + 1,867 边要算几秒，期间白屏；
③ 每次重开页面布局都变（不可复现）。
这里用 `nx.forceatlas2_layout` 预先算好坐标，前端只负责渲染。

## 图的语义

    节点 = 分子（InChIKey 去重）
    边   = Morgan 指纹 Tanimoto 相似度 ≥ 0.5
    颜色 = Louvain 社区（同一家族同色，来自 analyze_kg 的 node_metrics.csv）
    大小 = 器件数（热门分子大）

## 用法

    python -m samsx.viz_kg                      # 三种全出
    python -m samsx.viz_kg --only static        # 只要出版级图
    python -m samsx.viz_kg --only interactive
    python -m samsx.viz_kg --only pyvis
    python -m samsx.viz_kg --kg data/kg --analysis data/reports --out viz
"""

from __future__ import annotations

import argparse
import json
import warnings
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
try:
    from rdkit import RDLogger

    RDLogger.DisableLog("rdApp.*")
except Exception:  # noqa: BLE001
    pass

from . import config, molsim  # noqa: E402

DB = config.DB_ROOT

KG = DB / "05_kg"
AN = DB / "06_analysis"
OUT = DB / "07_viz"

SIM_THRESHOLD = 0.5

# 社区配色（tab20 变体，高对比）
PALETTE = [
    "#4E79A7", "#F28E2B", "#E15759", "#76B7B2", "#59A14F",
    "#EDC948", "#B07AA1", "#FF9DA7", "#9C755F", "#BAB0AC",
    "#8CD17D", "#86BCB6", "#D4A6C8", "#FFBE7D", "#499894",
    "#F1CE63", "#A0CBE8", "#B6992D", "#D37295", "#79706E",
]

_HTML = """<!DOCTYPE html>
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
  <span class="sub">{n_nodes} 个分子 · {n_edges} 条相似度边（Tanimoto ≥ {thr}）· 布局 ForceAtlas2</span>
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
const DATA = {payload};
const chart = echarts.init(document.getElementById('chart'), null, {{renderer: 'canvas'}});
const tip = document.getElementById('tip');
let labelsOn = true, edgesOn = true, currentHighlight = null;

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
      data: nodes,
      links: links,
      roam: true,
      draggable: true,
      zoom: 1.05,
      labelLayout: {{ hideOverlap: true }},
      emphasis: {{
        focus: 'adjacency',
        lineStyle: {{ width: 3, opacity: 0.9 }},
        label: {{ show: true, fontWeight: 'bold' }},
      }},
    }}],
  }};
}}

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
  if (p.dataType !== 'node') {{
    currentHighlight = null; chart.setOption(buildOption(null, '')); return;
  }}
  currentHighlight = (currentHighlight === p.data.id) ? null : p.data.id;
  chart.setOption(buildOption(currentHighlight, ''));
}});

// ── 搜索 ──
const searchEl = document.getElementById('search');
let timer = null;
searchEl.addEventListener('input', () => {{
  clearTimeout(timer);
  timer = setTimeout(() => {{
    chart.setOption(buildOption(currentHighlight, searchEl.value.trim().toLowerCase()));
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

_NOTES = """# 知识图谱可视化 · 怎么看

## 三个文件

| 文件 | 内容 | 用途 |
|---|---|---|
| **kg_interactive.html** | {n_nodes} 个分子 + {n_edges} 条相似度边 | 推荐先看这个：搜索、悬停、点节点高亮邻居 |
| kg_network_300dpi.png / kg_network.pdf | 同一张图的出版级版本 | 放论文/报告（PDF 是矢量，放大不糊） |
| graph_molecules.html | pyvis（vis.js）版分子家族图 | 不想依赖 CDN 时的备选 |
| graph_mol_device.html | Top {top_n} 分子 + 它们的器件 | 看哪些器件共享同一批分子（复合 SAM） |

## 操作

- **拖拽**：按住节点拖动；**缩放**：滚轮
- **悬停**：显示器件数、最高/中位 PCE、MW、骨架、锚定基团、家族
- **点击节点**：高亮它的所有邻居；再点一次取消
- **搜索框**：输入分子名直接定位（Esc 清空）

## 怎么读

**节点大小** = 器件数（越大表示这个分子在文献中出现越多）。
`Me-4PACz`、`2PACz`、`MeO-2PACz` 是最大的几个。

**颜色** = Louvain 社区（同一颜色 = 结构相似的分子家族）。

**边的粗细** = Tanimoto 相似度（{thr}–1.0），越粗越像。

**图 B** 里红色大节点 = 分子、蓝色小节点 = 器件；
一个蓝色节点连多个红色节点 = **复合 SAM 器件**。

## 注意

- 图很密是正常的（{n_edges} 条边）。先缩放到最大，再慢慢展开局部
- 想找某个分子用搜索框，不要用 Ctrl+F（节点是 canvas 画的，搜不到）
- 浏览器卡顿换 Chrome / Edge（Safari 对 canvas 支持较弱）
"""


# ═══════════════════════════════════════════════════════════
# 共享：建图 + 布局
# ═══════════════════════════════════════════════════════════
def _read_csv(path: Path) -> pd.DataFrame:
    """仓库里的 CSV 有的带 BOM，用 utf-8-sig 统一吃掉。"""
    return pd.read_csv(path, encoding="utf-8-sig")


def load_graph(kg: Path = KG, an: Path = AN, thr: float = SIM_THRESHOLD):
    """分子图：节点 = 有 SMILES 的分子，边 = Tanimoto ≥ thr。

    返回 networkx.Graph，节点属性：name / n_devices / pce_best / pce_median /
    community / mw / backbone / anchor；边属性：weight（相似度）。
    """
    import networkx as nx

    mol = _read_csv(kg / "nodes_molecules.csv")
    metrics = _read_csv(an / "node_metrics.csv")
    meta = metrics.set_index("mol_id").to_dict("index")

    rows = mol.set_index("mol_id")
    ids, edges = molsim.similarity(mol, thr)

    G = nx.Graph()
    for mid in ids:
        row = rows.loc[mid]
        G.add_node(
            mid,
            name=str(row["name"]),
            n_devices=float(row["n_devices"] or 0),
            pce_best=float(row["pce_best"]) if pd.notna(row["pce_best"]) else None,
            pce_median=float(row["pce_median"]) if pd.notna(row["pce_median"]) else None,
            community=int(meta.get(mid, {}).get("community", -1)),
            mw=float(row["mw"]) if pd.notna(row.get("mw")) else None,
            backbone=str(row.get("backbone") or ""),
            anchor=str(row.get("anchor") or ""),
        )

    for _, e in edges.iterrows():
        G.add_edge(e["src_mol_id"], e["dst_mol_id"], weight=float(e["tanimoto"]))

    print(f"图: {G.number_of_nodes()} 节点 / {G.number_of_edges()} 边")
    return G


def layout(G, max_iter: int = 1500, scaling_ratio: float = 8.0, gravity: float = 1.2):
    """ForceAtlas2 布局，坐标归一化到 [-500, 500]。失败退回 spring_layout。"""
    import networkx as nx

    try:
        pos = nx.forceatlas2_layout(
            G, max_iter=max_iter, scaling_ratio=scaling_ratio, gravity=gravity,
            strong_gravity=False, linlog=True, seed=42,
        )
        method = "ForceAtlas2"
    except Exception as exc:  # noqa: BLE001
        print(f"  ForceAtlas2 失败（{exc}），退回 spring_layout")
        pos = nx.spring_layout(G, k=0.35, iterations=300, seed=42)
        method = "spring"

    xy = np.array([[pos[n][0], pos[n][1]] for n in G.nodes()])
    # numpy 2.x 移除了 ndarray.ptp()，必须用 np.ptp()
    span = max(float(np.ptp(xy[:, 0])), float(np.ptp(xy[:, 1]))) or 1.0
    xy = (xy - xy.mean(axis=0)) / span * 1000.0
    out = {n: (float(xy[i, 0]), float(xy[i, 1])) for i, n in enumerate(G.nodes())}
    print(f"  布局完成（{method}）")
    return out, method


def _color(community: int) -> str:
    return PALETTE[community % len(PALETTE)] if community >= 0 else "#cccccc"


# ═══════════════════════════════════════════════════════════
# 输出 1：出版级静态图
# ═══════════════════════════════════════════════════════════
def render_static(G, pos: dict, out: Path, method: str = "ForceAtlas2") -> None:
    """matplotlib：PNG（300 DPI）+ PDF（矢量）。只标 Top 25 分子名。"""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    fig, ax = plt.subplots(figsize=(16, 14), dpi=300)
    fig.patch.set_facecolor("white")
    ax.set_facecolor("#fafafa")

    nodes = list(G.nodes())
    xy = np.array([pos[n] for n in nodes])
    ndev = np.array([G.nodes[n]["n_devices"] for n in nodes])
    comms = [G.nodes[n]["community"] for n in nodes]
    colors = [_color(c) for c in comms]
    sizes = 30 + (ndev ** 0.75) * 22  # matplotlib 用 area

    for u, v, d in G.edges(data=True):
        w = d.get("weight", 0.5)
        ax.plot([pos[u][0], pos[v][0]], [pos[u][1], pos[v][1]], color="#b0b0b0",
                alpha=0.12 + (w - 0.5) * 0.5,
                linewidth=0.3 + (w - 0.5) * 2.2,
                zorder=1, solid_capstyle="round")

    ax.scatter(xy[:, 0], xy[:, 1], s=sizes * 1.15,
               c="white", edgecolors="none", zorder=2, alpha=0.9)
    ax.scatter(xy[:, 0], xy[:, 1], s=sizes,
               c=colors, edgecolors="white", linewidths=0.8, zorder=3, alpha=0.95)

    for i in np.argsort(-ndev)[:25]:
        name = G.nodes[nodes[i]]["name"]
        if len(name) > 16:
            name = name[:15] + "…"
        ax.annotate(
            name, xy=(xy[i, 0], xy[i, 1]),
            xytext=(0, 9 + (sizes[i] ** 0.5) * 0.35), textcoords="offset points",
            ha="center", va="bottom", fontsize=8.5, fontweight="bold", color="#222222",
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="none", alpha=0.82),
            zorder=5,
        )

    ax.set_axis_off()
    ax.margins(0.06)
    ax.set_title(
        f"SAM molecular landscape — {G.number_of_nodes()} molecules, "
        f"{G.number_of_edges()} similarity edges (Tanimoto ≥ {SIM_THRESHOLD})\n"
        f"Node size = number of devices  ·  Color = Louvain community  ·  "
        f"Layout = {method}",
        fontsize=13, pad=18, color="#1a1a1a", linespacing=1.6,
    )

    cnt = Counter(comms)
    handles = [
        Line2D([0], [0], marker="o", color="none",
               markerfacecolor=_color(c), markeredgecolor="white", markersize=10,
               label=f"Community {c}  ({cnt[c]} molecules)")
        for c in [c for c, _ in cnt.most_common(10) if c >= 0]
    ]
    leg = ax.legend(handles=handles, loc="lower left", fontsize=8.5,
                    frameon=True, framealpha=0.92, edgecolor="#dddddd",
                    title="Major molecular families", title_fontsize=9.5,
                    ncol=2, columnspacing=1.2)
    leg.get_title().set_fontweight("bold")

    plt.tight_layout()
    png, pdf = out / "kg_network_300dpi.png", out / "kg_network.pdf"
    fig.savefig(png, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(pdf, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"  → {png.name}  ({png.stat().st_size / 1e6:.1f} MB)")
    print(f"  → {pdf.name}  ({pdf.stat().st_size / 1e6:.2f} MB)")


# ═══════════════════════════════════════════════════════════
# 输出 2：ECharts 交互图（坐标固定，打开即显示）
# ═══════════════════════════════════════════════════════════
def render_interactive(G, pos: dict, out: Path) -> None:
    """单个 HTML（ECharts）+ 一份可复用的 kg_data.js。"""
    nodes = [
        {
            "id": n, "name": d["name"],
            "x": round(pos[n][0], 2), "y": round(pos[n][1], 2),
            "n_devices": d["n_devices"], "pce_best": d["pce_best"],
            "pce_median": d["pce_median"], "community": d["community"],
            "mw": d["mw"], "backbone": d["backbone"], "anchor": d["anchor"],
        }
        for n, d in G.nodes(data=True)
    ]
    edges = [{"source": u, "target": v, "value": round(d["weight"], 3)}
             for u, v, d in G.edges(data=True)]

    (out / "kg_data.js").write_text(
        "window.KG_DATA = " + json.dumps({"nodes": nodes, "links": edges},
                                         ensure_ascii=False) + ";",
        encoding="utf-8")

    cnt = Counter(n["community"] for n in nodes)
    top_comms = [c for c, _ in cnt.most_common(12) if c >= 0]
    ndev_max = max(n["n_devices"] for n in nodes) or 1

    data_nodes = [{
        "id": n["id"], "name": n["name"], "x": n["x"], "y": n["y"],
        "symbolSize": round(6 + (n["n_devices"] / ndev_max) ** 0.55 * 49, 1),
        "itemStyle": {"color": _color(n["community"]),
                      "borderColor": "white", "borderWidth": 1.2},
        "category": n["community"], "value": n["n_devices"], "raw": n,
    } for n in nodes]

    data_links = [{
        "source": e["source"], "target": e["target"],
        "lineStyle": {
            "width": round(0.4 + (e["value"] - 0.5) * 2.4, 2),
            "opacity": round(0.10 + (e["value"] - 0.5) * 0.55, 3),
            "curveness": 0.0,
        },
    } for e in edges]

    payload = {
        "nodes": data_nodes,
        "links": data_links,
        "categories": [
            {"name": f"家族 {c}（{cnt[c]} 分子）", "itemStyle": {"color": _color(c)}}
            for c in top_comms
        ],
        "topComms": top_comms,
    }

    html = _HTML.format(
        n_nodes=len(nodes), n_edges=len(edges), thr=SIM_THRESHOLD,
        payload=json.dumps(payload, ensure_ascii=False),
    )
    path = out / "kg_interactive.html"
    path.write_text(html, encoding="utf-8")
    print(f"  → {path.name}  ({path.stat().st_size / 1024:.0f} KB)")
    print(f"  → kg_data.js")


# ═══════════════════════════════════════════════════════════
# 输出 3：pyvis（免 CDN）+ 分子-器件二分图
# ═══════════════════════════════════════════════════════════
def render_pyvis(G, pos: dict, out: Path, kg: Path = KG, top_n: int = 80) -> None:
    """图 A 分子家族（pyvis）+ 图 B 分子-器件二分（Top N 分子）。"""
    from pyvis.network import Network

    # ── 图 A：分子家族 ──
    net = Network(height="900px", width="100%", bgcolor="#ffffff",
                  font_color="#222222", directed=False)
    net.barnes_hut(gravity=-8000, central_gravity=0.3,
                   spring_length=120, spring_strength=0.05, damping=0.09)

    for mid, d in G.nodes(data=True):
        n = float(d["n_devices"] or 0)
        title = (
            f"<b>{d['name']}</b><br>器件数: {int(n)}<br>"
            f"最高 PCE: {d['pce_best'] if d['pce_best'] is not None else '—'}<br>"
            f"中位 PCE: {d['pce_median'] if d['pce_median'] is not None else '—'}<br>"
            f"MW: {d['mw'] if d['mw'] is not None else '—'}<br>"
            f"骨架: {d['backbone'] or '—'}<br>社区: {d['community']}"
        )
        net.add_node(mid, label=d["name"][:18], title=title,
                     color=_color(d["community"]),
                     size=min(8 + (n ** 0.6) * 3.2, 60),
                     borderWidth=1, font={"size": 11, "face": "arial"})

    for u, v, d in G.edges(data=True):
        s = d["weight"]
        net.add_edge(u, v, value=s, title=f"Tanimoto {s:.2f}",
                     color={"opacity": 0.22}, width=0.5 + (s - 0.5) * 4)

    net.write_html(str(out / "graph_molecules.html"), notebook=False,
                   open_browser=False)
    print(f"  → graph_molecules.html  "
          f"({G.number_of_nodes()} 节点 / {G.number_of_edges()} 边)")

    # ── 图 B：分子-器件二分 ──
    dev = _read_csv(kg / "nodes_devices.csv")
    e_md = _read_csv(kg / "edges_mol_device.csv")
    top = sorted(G.nodes(data=True), key=lambda kv: -kv[1]["n_devices"])[:top_n]
    top_ids = {mid for mid, _ in top}
    sub = e_md[e_md["mol_id"].isin(top_ids)]
    dev_info = dev.set_index("device_id").to_dict("index")
    print(f"  图 B: {len(top_ids)} 分子 + {sub['device_id'].nunique()} 器件, "
          f"{len(sub)} 条边")

    net2 = Network(height="900px", width="100%", bgcolor="#ffffff",
                   font_color="#222222", directed=False)
    net2.force_atlas_2based(gravity=-60, central_gravity=0.015,
                            spring_length=90, spring_strength=0.06)

    for mid, d in top:
        n = float(d["n_devices"] or 0)
        net2.add_node(
            f"m:{mid}", label=d["name"][:18],
            title=(f"<b>{d['name']}</b><br>器件数: {int(n)}<br>"
                   f"最高 PCE: {d['pce_best']}<br>中位: {d['pce_median']}"),
            color="#d62728", size=10 + (n ** 0.55) * 3.5, shape="dot",
            font={"size": 12, "face": "arial", "color": "#8b0000"},
        )

    for did in set(sub["device_id"]):
        d = dev_info.get(did, {})
        net2.add_node(
            f"d:{did}", label="",
            title=(f"PCE {d.get('pce')}<br>VOC {d.get('voc')} "
                   f"JSC {d.get('jsc')} FF {d.get('ff')}<br>"
                   f"{d.get('arch')}<br>{d.get('stack_text') or ''}"),
            color="#1f77b4", size=4, shape="dot",
        )

    for _, r in sub.iterrows():
        net2.add_edge(f"m:{r['mol_id']}", f"d:{r['device_id']}",
                      value=1, color={"opacity": 0.15}, width=0.4)

    net2.write_html(str(out / "graph_mol_device.html"), notebook=False,
                    open_browser=False)
    print("  → graph_mol_device.html")


def write_notes(out: Path, G, top_n: int = 80) -> None:
    (out / "viz_notes.md").write_text(
        _NOTES.format(n_nodes=G.number_of_nodes(), n_edges=G.number_of_edges(),
                      thr=SIM_THRESHOLD, top_n=top_n),
        encoding="utf-8")
    print("  → viz_notes.md")


# ═══════════════════════════════════════════════════════════
def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="知识图谱可视化（一张图三种输出）")
    ap.add_argument("--only", choices=["static", "interactive", "pyvis", "all"],
                    default="all", help="只出其中一种（默认全出）")
    ap.add_argument("--kg", type=Path, default=KG, help="节点/边 CSV 目录")
    ap.add_argument("--analysis", type=Path, default=AN,
                    help="analyze_kg 的产物目录（含 node_metrics.csv）")
    ap.add_argument("--out", type=Path, default=OUT, help="输出目录")
    ap.add_argument("--top-n", type=int, default=80,
                    help="图 B 展开的分子数")
    args = ap.parse_args(argv)

    args.out.mkdir(parents=True, exist_ok=True)
    G = load_graph(args.kg, args.analysis)
    pos, method = layout(G)

    if args.only in ("static", "all"):
        print("静态图（PNG 300 DPI + PDF）...")
        render_static(G, pos, args.out, method)
    if args.only in ("interactive", "all"):
        print("交互图（ECharts）...")
        render_interactive(G, pos, args.out)
    if args.only in ("pyvis", "all"):
        print("pyvis（vis.js）+ 分子-器件二分图...")
        render_pyvis(G, pos, args.out, kg=args.kg, top_n=args.top_n)
    write_notes(args.out, G, args.top_n)

    print(f"\n输出目录: {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

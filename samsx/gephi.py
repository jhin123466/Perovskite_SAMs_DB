"""Gephi 导出：CSV 导入包 + 带布局的 GEXF。

## 两种产物，先挑一个

| 产物 | 文件 | 什么时候用 |
|---|---|---|
| **GEXF**（推荐） | `kg_families.gexf` | 想直接看图：坐标、颜色、大小、标签都已设好，双击打开即可 |
| **CSV 导入包** | `A_*/` `B_*/` `C_*/` | 想在 Gephi 里自己调布局/外观，或要分子-器件、完整多层图 |

## 为什么 GEXF 比 CSV 省事

CSV 导入后还要 ① 跑布局（20–40 秒，参数难调——曾被反馈"边太长、点太小"）
② 手动设颜色、大小、标签。GEXF 是 Gephi 原生格式，可以直接带
`viz:position` / `viz:size` / `viz:color` / `viz:label`，打开即排好。

布局用 `scaling_ratio=2.5` + `gravity=3.0`（比可视化版更紧），
就是为了解决"边太长"；节点大小按器件数映射到 8–100 px。

## 三个 CSV 包

| 包 | 内容 | 用途 |
|---|---|---|
| **A 分子家族图** | 269 分子 + 1,867 相似度边 | 分子家族结构（主图） |
| B 分子-器件图 | 269 分子 + 2,551 器件 + 2,696 边 | 器件共享关系（较密） |
| C 完整图 | A + B + 骨架 + 锚定 + 论文 | 全貌（很密，慎用） |

## 编码

Gephi 对 UTF-8 无 BOM 支持最好；同目录另存一份 `_gbk.csv`（GB18030），
中文乱码时改用它。

## 用法

    python -m samsx.gephi                    # GEXF + 三个 CSV 包
    python -m samsx.gephi --only gexf
    python -m samsx.gephi --only packs
    python -m samsx.gephi --kg data/kg --analysis data/reports --out out/

导入步骤与出图参数见 [`docs/gephi_guide.md`](../docs/gephi_guide.md)。
"""

from __future__ import annotations

import argparse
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

from . import config, viz_kg  # noqa: E402

DB = config.DB_ROOT

KG = DB / "05_kg"
AN = DB / "06_analysis"
OUT = DB / "08_gephi"

# GEXF 用的布局参数：比 viz_kg 默认更紧（曾被反馈"边太长、点太小"）
GEXF_SCALING = 2.5
GEXF_GRAVITY = 3.0

_NODE_ATTRS = [
    ("community", "Community", "integer"),
    ("n_devices", "Devices", "double"),
    ("n_papers", "Papers", "double"),
    ("pce_best", "PCE_best", "double"),
    ("pce_median", "PCE_median", "double"),
    ("mw", "MW", "double"),
    ("anchor", "Anchor", "string"),
    ("backbone", "Backbone", "string"),
    ("smiles", "SMILES", "string"),
]


def _read_csv(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, encoding="utf-8-sig")


def _xml_esc(s: str) -> str:
    return (s.replace("&", "&amp;").replace("<", "&lt;")
             .replace(">", "&gt;").replace('"', "&quot;"))


def _hex_to_rgb(h: str) -> tuple[int, int, int]:
    h = h.lstrip("#")
    return int(h[0:2], 16), int(h[2:4], 16), int(h[4:6], 16)


# ═══════════════════════════════════════════════════════════
# GEXF
# ═══════════════════════════════════════════════════════════
def write_gexf(G, pos: dict, mol: pd.DataFrame, out: Path) -> Path:
    """带坐标/颜色/大小/标签的 GEXF，打开即排好。"""
    rows = mol.set_index("mol_id")
    ndev_max = max((d["n_devices"] for _, d in G.nodes(data=True)), default=1) or 1

    L: list[str] = []
    A = L.append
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
    A('    <attributes class="node">')
    for aid, title, atype in _NODE_ATTRS:
        A(f'      <attribute id="{aid}" title="{title}" type="{atype}"/>')
    A('    </attributes>')
    A('    <attributes class="edge">')
    A('      <attribute id="w" title="Similarity" type="double"/>')
    A('    </attributes>')

    A('    <nodes>')
    for n, d in G.nodes(data=True):
        row = rows.loc[n]
        x, y = pos[n]
        size = 8.0 + (d["n_devices"] / ndev_max) ** 0.6 * 92.0
        r, g, b = _hex_to_rgb(viz_kg._color(d["community"]))
        A(f'      <node id="{n}" label="{_xml_esc(d["name"])}">')
        A('        <attvalues>')
        A(f'          <attvalue for="community" value="{d["community"]}"/>')
        A(f'          <attvalue for="n_devices" value="{d["n_devices"]:.0f}"/>')
        A(f'          <attvalue for="n_papers" '
          f'value="{float(row.get("n_papers") or 0):.0f}"/>')
        for key in ("pce_best", "pce_median", "mw"):
            if d[key] is not None:
                A(f'          <attvalue for="{key}" value="{d[key]:.2f}"/>')
        for key in ("anchor", "backbone"):
            if d[key]:
                A(f'          <attvalue for="{key}" value="{_xml_esc(d[key])}"/>')
        A(f'          <attvalue for="smiles" '
          f'value="{_xml_esc(str(row["smiles"]))}"/>')
        A('        </attvalues>')
        A('        <viz:color r="%d" g="%d" b="%d"/>' % (r, g, b))
        A(f'        <viz:size value="{size:.1f}"/>')
        A(f'        <viz:position x="{x:.2f}" y="{y:.2f}" z="0"/>')
        A('      </node>')
    A('    </nodes>')

    A('    <edges>')
    for k, (u, v, d) in enumerate(G.edges(data=True)):
        w = d.get("weight", 0.5)
        ew = 0.3 + (w - 0.5) * 4.4
        alpha = min(0.10 + (w - 0.5) * 1.2, 0.75)
        A(f'      <edge id="{k}" source="{u}" target="{v}" weight="{w:.4f}">')
        A(f'        <attvalue for="w" value="{w:.4f}"/>')
        A(f'        <viz:thickness value="{ew:.2f}"/>')
        A(f'        <viz:color r="170" g="170" b="170" a="{alpha:.2f}"/>')
        A('      </edge>')
    A('    </edges>')
    A('  </graph>')
    A('</gexf>')

    path = out / "kg_families.gexf"
    path.write_text("\n".join(L), encoding="utf-8")
    print(f"  → {path.name}  ({path.stat().st_size / 1024:.0f} KB，"
          f"{G.number_of_nodes()} 节点 / {G.number_of_edges()} 边)")
    return path


# ═══════════════════════════════════════════════════════════
# CSV 导入包
# ═══════════════════════════════════════════════════════════
def _mol_nodes(mol: pd.DataFrame, metrics: pd.DataFrame) -> pd.DataFrame:
    """分子节点表（Gephi 列名约定：Id / Label）。"""
    meta = metrics.set_index("mol_id").to_dict("index")
    rows = []
    for _, r in mol.iterrows():
        comm = int(meta.get(r["mol_id"], {}).get("community", -1))
        rows.append({
            "Id": r["mol_id"],
            "Label": r["name"],
            "Community": comm,
            "Color": viz_kg._color(comm),
            "N_devices": int(r["n_devices"] or 0),
            "N_papers": int(r["n_papers"] or 0),
            "PCE_best": round(float(r["pce_best"]), 2) if pd.notna(r["pce_best"]) else "",
            "PCE_median": round(float(r["pce_median"]), 2) if pd.notna(r["pce_median"]) else "",
            "MW": round(float(r["mw"]), 2) if pd.notna(r.get("mw")) else "",
            "Formula": r.get("formula") or "",
            "Anchor": r.get("anchor") or "",
            "Backbone": r.get("backbone") or "",
            "Num_rings": int(r["num_rings"]) if pd.notna(r.get("num_rings")) else "",
            "LogP": round(float(r["logp"]), 2) if pd.notna(r.get("logp")) else "",
            "SMILES": r["smiles"],
            "Scaffold": str(r.get("scaffold_smiles") or "")[:80],
        })
    return pd.DataFrame(rows)


def _blank_node(nid: str, label: str, ntype: str, color: str,
                n_devices: int | str = "", n_papers: int | str = "") -> dict:
    """非分子节点（器件/骨架/锚定/论文）共用的空行。"""
    return {"Id": nid, "Label": label, "Node_type": ntype, "Community": -1,
            "Color": color, "N_devices": n_devices, "N_papers": n_papers,
            "PCE_best": "", "PCE_median": "", "MW": "", "Formula": "",
            "Anchor": "", "Backbone": "", "Num_rings": "", "LogP": "",
            "SMILES": "", "Scaffold": ""}


def _write_pack(out: Path, name: str, nodes: pd.DataFrame,
                edges: pd.DataFrame) -> None:
    d = out / name
    d.mkdir(exist_ok=True)
    for df, stem in ((nodes, "nodes"), (edges, "edges")):
        df.to_csv(d / f"{stem}.csv", index=False, encoding="utf-8")
        try:
            df.to_csv(d / f"{stem}_gbk.csv", index=False, encoding="gb18030")
        except Exception:  # noqa: BLE001
            pass
    print(f"  → {name}/  ({len(nodes)} 节点 / {len(edges)} 边)")


def write_packs(G, mol: pd.DataFrame, metrics: pd.DataFrame,
                kg: Path, out: Path) -> None:
    """包 A（分子家族）/ B（分子-器件）/ C（完整多层）。"""
    nodes_a = _mol_nodes(mol, metrics)
    edges_a = pd.DataFrame([
        {"Source": u, "Target": v, "Type": "Undirected",
         "Weight": round(d["weight"], 4)}
        for u, v, d in G.edges(data=True)
    ])
    _write_pack(out, "A_molecular_families", nodes_a, edges_a)

    # ── 包 B：分子-器件 ──
    dev = _read_csv(kg / "nodes_devices.csv")
    e_md = _read_csv(kg / "edges_mol_device.csv")
    nodes_m = nodes_a.copy()
    nodes_m["Node_type"] = "Molecule"
    dev_rows = [
        _blank_node(r["device_id"], str(r.get("condition_label") or "")[:40],
                    "Device", "#1f77b4", n_devices=1, n_papers=1)
        | {"PCE_best": round(float(r["pce"]), 2) if pd.notna(r["pce"]) else ""}
        for _, r in dev.iterrows()
    ]
    nodes_b = pd.concat([nodes_m, pd.DataFrame(dev_rows)], ignore_index=True)
    edges_b = pd.DataFrame([
        {"Source": r["mol_id"], "Target": r["device_id"],
         "Type": "Undirected", "Weight": 1.0}
        for _, r in e_md.iterrows()
    ])
    _write_pack(out, "B_molecule_device", nodes_b, edges_b)

    # ── 包 C：完整多层 ──
    extra = []
    for _, r in _read_csv(kg / "nodes_scaffolds.csv").iterrows():
        extra.append(_blank_node(f"scaf:{r['scaffold_id']}",
                                 str(r["scaffold_id"])[:40], "Scaffold",
                                 "#8c8c8c", n_devices=int(r["n_devices"])))
    for _, r in _read_csv(kg / "nodes_anchors.csv").iterrows():
        extra.append(_blank_node(f"anc:{r['anchor_id']}", str(r["anchor_id"]),
                                 "Anchor", "#e377c2", n_devices=int(r["n_devices"])))
    for _, r in _read_csv(kg / "nodes_papers.csv").iterrows():
        extra.append(_blank_node(f"paper:{r['paper_id']}", str(r["doi"]), "Paper",
                                 "#c7c7c7", n_devices=int(r["n_devices"]), n_papers=1))

    nodes_c = nodes_b.copy()
    mask = nodes_c["Node_type"] == "Device"
    nodes_c.loc[mask, "Label"] = nodes_c.loc[mask, "Id"].str[-24:]
    nodes_c = pd.concat([nodes_c, pd.DataFrame(extra)], ignore_index=True)

    e_extra = [
        {"Source": r["mol_id"], "Target": f"scaf:{r['scaffold_id']}",
         "Type": "Undirected", "Weight": 0.5}
        for _, r in _read_csv(kg / "edges_mol_scaffold.csv").iterrows()
    ] + [
        {"Source": r["mol_id"], "Target": f"anc:{r['anchor_id']}",
         "Type": "Undirected", "Weight": 0.5}
        for _, r in _read_csv(kg / "edges_mol_anchor.csv").iterrows()
    ] + [
        {"Source": r["device_id"], "Target": f"paper:{r['paper_id']}",
         "Type": "Undirected", "Weight": 0.3}
        for _, r in _read_csv(kg / "edges_device_paper.csv").iterrows()
    ]
    edges_c = pd.concat([edges_b, pd.DataFrame(e_extra)], ignore_index=True)
    _write_pack(out, "C_full_multilayer", nodes_c, edges_c)


# ═══════════════════════════════════════════════════════════
def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Gephi 导出（GEXF + CSV 导入包）")
    ap.add_argument("--only", choices=["gexf", "packs", "all"], default="all")
    ap.add_argument("--kg", type=Path, default=KG, help="节点/边 CSV 目录")
    ap.add_argument("--analysis", type=Path, default=AN,
                    help="analyze_kg 的产物目录（含 node_metrics.csv）")
    ap.add_argument("--out", type=Path, default=OUT, help="输出目录")
    args = ap.parse_args(argv)

    args.out.mkdir(parents=True, exist_ok=True)
    mol = _read_csv(args.kg / "nodes_molecules.csv")
    metrics = _read_csv(args.analysis / "node_metrics.csv")

    G = viz_kg.load_graph(args.kg, args.analysis)
    pos, _ = viz_kg.layout(G, max_iter=2000, scaling_ratio=GEXF_SCALING,
                           gravity=GEXF_GRAVITY)
    # Gephi 视口舒适范围是 ±400
    xy = np.array([pos[n] for n in G.nodes()]) * 0.8
    pos = {n: (float(xy[i, 0]), float(xy[i, 1])) for i, n in enumerate(G.nodes())}

    if args.only in ("gexf", "all"):
        print("GEXF（带布局）...")
        write_gexf(G, pos, mol, args.out)
    if args.only in ("packs", "all"):
        print("CSV 导入包...")
        write_packs(G, mol, metrics, args.kg, args.out)

    print(f"\n输出目录: {args.out}")
    print("导入步骤与出图参数: docs/gephi_guide.md")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

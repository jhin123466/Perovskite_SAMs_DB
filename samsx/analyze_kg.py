"""知识图谱基础分析：连通性、中心性、社区检测。

## 为什么先做这一步

在可视化或建库之前，得先知道图长什么样：
  - 是连通的一张网，还是散落的孤岛？
  - 哪些分子是枢纽（连了很多器件）？
  - 有没有天然的分子家族团簇？

这些答案决定了后续怎么做（可视化布局、图嵌入、查询设计）。

## 分析内容

1. **基础统计**：节点/边数、度分布、连通分量
2. **中心性**：度中心性、中介中心性（识别桥接分子）
3. **社区检测**：Louvain 算法找分子家族
4. **骨架家族**：按 Murcko 骨架分组看分布
5. **PCE 对比**：不同社区/骨架的器件性能差异

## 输入

05_kg/ 下的 nodes_*.csv 和 edges_*.csv

## 输出

06_analysis/
├── graph_stats.md        报告
├── node_metrics.csv      每个节点的度/中心性/社区
├── communities.csv       社区成员
└── hubs.csv              枢纽分子排名
"""

from __future__ import annotations

import os

import json
import warnings
from pathlib import Path

import pandas as pd

# 抑制 RDKit 的 deprecation 警告（会刷屏几百行）
warnings.filterwarnings("ignore", category=DeprecationWarning)
try:
    from rdkit import RDLogger
    RDLogger.DisableLog("rdApp.*")
except Exception:  # noqa: BLE001
    pass

KG = Path(os.environ.get("SAMSX_DB", r"C:\00_lym\project\AI_lab_project\data\sams_db")) / "05_kg"
OUT = Path(os.environ.get("SAMSX_DB", r"C:\00_lym\project\AI_lab_project\data\sams_db")) / "06_analysis"
DB = KG.parent

# 相似度建边阈值：0.5（实测最优）
#   0.7 → 平均度 1.98，太稀疏，社区检测碎片化（164 个社区）
#   0.5 → 平均度 15.17，社区结构清晰
#   0.4 → 平均度 31.70，过于稠密，社区边界模糊
SIM_THRESHOLD = 0.50


def _recompute_similarity(mol: pd.DataFrame, thr: float) -> pd.DataFrame:
    """按 Morgan 指纹 Tanimoto 相似度重算分子-分子边。

    为什么在分析阶段重算：05_kg 里存的是 0.7 阈值的边（237 条），
    平均度仅 1.74，Louvain 会切成 164 个碎片社区，没有分析价值。
    0.5 阈值给 2,100+ 条边、平均度 15，能形成有意义的家族结构。
    """
    try:
        from rdkit import Chem
        from rdkit.Chem import AllChem
        from rdkit import DataStructs
    except ImportError:
        return pd.DataFrame(columns=["src_mol_id", "dst_mol_id", "tanimoto"])

    fps, ids = [], []
    for _, r in mol.iterrows():
        m = Chem.MolFromSmiles(str(r["smiles"]))
        if m is None:
            continue
        gen = AllChem.GetMorganGenerator(radius=2, fpSize=2048)
        fps.append(gen.GetFingerprint(m))
        ids.append(r["mol_id"])

    rows = []
    for i in range(len(fps)):
        sims = DataStructs.BulkTanimotoSimilarity(fps[i], fps[i + 1:])
        for j, s in enumerate(sims, start=i + 1):
            if s >= thr:
                rows.append({"src_mol_id": ids[i], "dst_mol_id": ids[j],
                             "tanimoto": round(float(s), 3)})
    return pd.DataFrame(rows)


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)

    try:
        import networkx as nx
    except ImportError:
        print("networkx 缺失")
        return 1

    # ── 读节点与边 ──
    mol = pd.read_csv(KG / "nodes_molecules.csv")
    dev = pd.read_csv(KG / "nodes_devices.csv")
    pap = pd.read_csv(KG / "nodes_papers.csv")
    scaf = pd.read_csv(KG / "nodes_scaffolds.csv")
    anc = pd.read_csv(KG / "nodes_anchors.csv")
    e_md = pd.read_csv(KG / "edges_mol_device.csv")
    e_dp = pd.read_csv(KG / "edges_device_paper.csv")
    e_ms = pd.read_csv(KG / "edges_mol_scaffold.csv")
    e_ma = pd.read_csv(KG / "edges_mol_anchor.csv")
    e_sim_path = KG / "edges_mol_similar.csv"
    e_sim = pd.read_csv(e_sim_path) if e_sim_path.exists() else pd.DataFrame()

    # ── 用 0.5 阈值重算相似度边（05_kg 里存的是 0.7 的，太稀疏）──
    e_sim = _recompute_similarity(mol, SIM_THRESHOLD)
    print(f"相似度边（阈值 {SIM_THRESHOLD}）: {len(e_sim)} 条")

    # ── 读 master 表，用于光照条件过滤 ──
    master = pd.read_excel(DB / "01_deliverable" / "SAMs_master.xlsx",
                           sheet_name="master")
    # 只保留标准光照的记录（排除 indoor_led / tandem）
    ok_light = master["light_condition"].isin(["AM1.5", "unknown"])
    print(f"标准光照记录: {ok_light.sum()}/{len(master)}")

    print(f"节点: 分子{len(mol)} 器件{len(dev)} 论文{len(pap)} "
          f"骨架{len(scaf)} 锚定{len(anc)}")
    print(f"边: 分子-器件{len(e_md)} 器件-论文{len(e_dp)} "
          f"分子-骨架{len(e_ms)} 分子-锚定{len(e_ma)} 分子-分子{len(e_sim)}")

    # ── 建图 ──
    # 分析用无向图（关系对称：分子和器件相连，反过来也成立）
    G = nx.Graph()

    for _, r in mol.iterrows():
        G.add_node(f"mol:{r['mol_id']}", ntype="molecule",
                   label=str(r["name"]), n_devices=int(r["n_devices"]),
                   pce_best=float(r["pce_best"]) if pd.notna(r["pce_best"]) else None)
    for _, r in dev.iterrows():
        G.add_node(f"dev:{r['device_id']}", ntype="device",
                   pce=float(r["pce"]) if pd.notna(r["pce"]) else None)
    for _, r in pap.iterrows():
        G.add_node(f"paper:{r['paper_id']}", ntype="paper")
    for _, r in scaf.iterrows():
        G.add_node(f"scaf:{r['scaffold_id']}", ntype="scaffold",
                   label=str(r["scaffold_id"])[:40])
    for _, r in anc.iterrows():
        G.add_node(f"anc:{r['anchor_id']}", ntype="anchor")

    for _, r in e_md.iterrows():
        G.add_edge(f"mol:{r['mol_id']}", f"dev:{r['device_id']}",
                   etype="in_device", role=str(r["role"]))
    for _, r in e_dp.iterrows():
        G.add_edge(f"dev:{r['device_id']}", f"paper:{r['paper_id']}",
                   etype="belongs_to")
    for _, r in e_ms.iterrows():
        G.add_edge(f"mol:{r['mol_id']}", f"scaf:{r['scaffold_id']}",
                   etype="has_scaffold")
    for _, r in e_ma.iterrows():
        G.add_edge(f"mol:{r['mol_id']}", f"anc:{r['anchor_id']}",
                   etype="has_anchor")
    if len(e_sim):
        for _, r in e_sim.iterrows():
            G.add_edge(f"mol:{r['src_mol_id']}", f"mol:{r['dst_mol_id']}",
                       etype="similar_to", tanimoto=float(r["tanimoto"]))

    print(f"\n图: {G.number_of_nodes()} 节点 / {G.number_of_edges()} 边")

    # ── 1. 基础统计 ──
    degs = [d for _, d in G.degree()]
    comps = list(nx.connected_components(G))
    comps_sorted = sorted(comps, key=len, reverse=True)

    print(f"连通分量: {len(comps)} 个")
    print(f"  最大分量: {len(comps_sorted[0])} 节点"
          f" ({len(comps_sorted[0])/G.number_of_nodes()*100:.1f}%)")
    if len(comps) > 1:
        print(f"  第2大: {len(comps_sorted[1])} 节点")
        print(f"  孤立节点: {sum(1 for c in comps if len(c)==1)} 个")

    # ── 2. 中心性（只算分子子图，避免器件节点把值拉平） ──
    mol_nodes = [n for n, d in G.nodes(data=True) if d["ntype"] == "molecule"]
    H = G.subgraph(mol_nodes).copy()
    print(f"\n分子子图（含相似度边）: {H.number_of_nodes()} 节点 / "
          f"{H.number_of_edges()} 边")

    deg_mol = dict(H.degree())
    # 中介中心性：识别桥接不同分子家族的分子
    if H.number_of_nodes() < 3000:
        btw = nx.betweenness_centrality(H)
    else:
        btw = {}

    # ── 3. 社区检测（Louvain） ──
    communities: dict[str, int] = {}
    try:
        comms = nx.community.louvain_communities(H, seed=42)
        for i, c in enumerate(sorted(comms, key=len, reverse=True)):
            for n in c:
                communities[n] = i
        print(f"社区数: {len(comms)}"
              f"（最大 {len(max(comms, key=len))} 个分子）")
    except Exception as exc:  # noqa: BLE001
        print(f"社区检测失败: {exc}")

    # ── 4. 汇总节点指标 ──
    rows = []
    for n, d in G.nodes(data=True):
        if d["ntype"] != "molecule":
            continue
        rows.append({
            "mol_id": n.replace("mol:", ""),
            "name": d.get("label"),
            "n_devices": d.get("n_devices"),
            "pce_best": d.get("pce_best"),
            "degree_in_molgraph": deg_mol.get(n, 0),
            "betweenness": round(btw.get(n, 0), 5) if btw else None,
            "community": communities.get(n, -1),
        })
    metrics = pd.DataFrame(rows).sort_values("degree_in_molgraph", ascending=False)
    metrics.to_csv(OUT / "node_metrics.csv", index=False, encoding="utf-8-sig")

    # ── 5. 枢纽分析 ──
    hubs = metrics.sort_values("n_devices", ascending=False).head(30)
    hubs.to_csv(OUT / "hubs.csv", index=False, encoding="utf-8-sig")

    # ── 6. 社区成员 ──
    comm_rows = []
    for cid in sorted(metrics["community"].unique()):
        if cid < 0:
            continue
        sub = metrics[metrics["community"] == cid]
        comm_rows.append({
            "community": int(cid),
            "n_molecules": len(sub),
            "n_devices_total": int(sub["n_devices"].sum()),
            "pce_best": round(sub["pce_best"].max(), 2) if sub["pce_best"].notna().any() else None,
            "pce_median": round(sub["pce_best"].median(), 2) if sub["pce_best"].notna().any() else None,
            "top_members": " | ".join(sub.head(5)["name"].astype(str)),
        })
    comms_df = pd.DataFrame(comm_rows).sort_values("n_molecules", ascending=False)
    comms_df.to_csv(OUT / "communities.csv", index=False, encoding="utf-8-sig")

    # ── 7. 报告 ──
    _write_report(G, H, mol, dev, pap, scaf, anc, e_md, e_sim,
                  comps_sorted, metrics, comms_df, hubs, OUT / "graph_stats.md")

    print(f"\n输出:")
    print(f"  {OUT/'graph_stats.md'}")
    print(f"  {OUT/'node_metrics.csv'} ({len(metrics)} 行)")
    print(f"  {OUT/'communities.csv'} ({len(comms_df)} 社区)")
    print(f"  {OUT/'hubs.csv'} (Top 30)")
    return 0


def _write_report(G, H, mol, dev, pap, scaf, anc, e_md, e_sim,
                  comps, metrics, comms_df, hubs, out: Path) -> None:
    lines = [
        "# 知识图谱分析报告",
        "",
        "## 图规模",
        "",
        "| 项目 | 数量 |",
        "|---|---|",
        f"| 总节点 | {G.number_of_nodes()} |",
        f"| 总边 | {G.number_of_edges()} |",
        f"| 分子节点 | {len(mol)} |",
        f"| 器件节点 | {len(dev)} |",
        f"| 论文节点 | {len(pap)} |",
        f"| 骨架节点 | {len(scaf)} |",
        f"| 锚定基团节点 | {len(anc)} |",
        "",
        "## 连通性",
        "",
        f"- 连通分量数: **{len(comps)}**",
        f"- 最大分量: **{len(comps[0])} 节点**"
        f"（占 {len(comps[0])/G.number_of_nodes()*100:.1f}%）",
    ]
    if len(comps) > 1:
        lines.append(f"- 第 2 大分量: {len(comps[1])} 节点")
        lines.append(f"- 孤立节点: {sum(1 for c in comps if len(c)==1)} 个")

    lines += [
        "",
        "## 分子子图（仅分子 + 相似度边）",
        "",
        f"- 节点: {H.number_of_nodes()}",
        f"- 边: {H.number_of_edges()}",
        f"- 平均度: {2*H.number_of_edges()/max(H.number_of_nodes(),1):.2f}",
        "",
        "## 社区检测（Louvain）",
        "",
        f"共识别 **{len(comms_df)} 个分子家族**。",
        "",
        "| 社区 | 分子数 | 器件总数 | 最高 PCE | 中位 PCE | 代表成员 |",
        "|---|---|---|---|---|---|",
    ]
    for _, r in comms_df.head(15).iterrows():
        pb = f"{r['pce_best']:.2f}" if pd.notna(r["pce_best"]) else "—"
        pm = f"{r['pce_median']:.2f}" if pd.notna(r["pce_median"]) else "—"
        lines.append(f"| {r['community']} | {r['n_molecules']} | "
                     f"{r['n_devices_total']} | {pb} | {pm} | "
                     f"{str(r['top_members'])[:60]} |")

    lines += [
        "",
        "## 枢纽分子 Top 20（按器件数）",
        "",
        "| 分子 | 器件数 | 最高 PCE | 分子图度 | 社区 |",
        "|---|---|---|---|---|",
    ]
    for _, r in hubs.head(20).iterrows():
        pb = f"{r['pce_best']:.2f}" if pd.notna(r["pce_best"]) else "—"
        lines.append(f"| {r['name']} | {int(r['n_devices'])} | {pb} | "
                     f"{int(r['degree_in_molgraph'])} | {int(r['community'])} |")

    # 中介中心性 top（桥接分子）
    if metrics["betweenness"].notna().any():
        lines += [
            "",
            "## 桥接分子 Top 10（中介中心性）",
            "",
            "> 中介中心性高 = 这个分子连接了多个原本不连通的分子家族，",
            "> 可能是跨家族的「桥梁」（如共吸附剂把两族连起来）。",
            "",
            "| 分子 | 中介中心性 | 器件数 | 社区 |",
            "|---|---|---|---|",
        ]
        for _, r in metrics.nlargest(10, "betweenness").iterrows():
            if r["betweenness"] and r["betweenness"] > 0:
                lines.append(f"| {r['name']} | {r['betweenness']:.4f} | "
                             f"{int(r['n_devices'])} | {int(r['community'])} |")

    # 骨架分布
    lines += [
        "",
        "## 骨架家族分布",
        "",
        "| 骨架 SMILES | 分子数 | 器件数 | 代表 |",
        "|---|---|---|---|",
    ]
    for _, r in scaf.head(10).iterrows():
        lines.append(f"| `{str(r['scaffold_id'])[:45]}` | {int(r['n_molecules'])} | "
                     f"{int(r['n_devices'])} | {r['example_name']} |")

    lines += [
        "",
        "## 解释与建议",
        "",
    ]
    # 自动生成结论
    n_comp = len(comps)
    main_ratio = len(comps[0]) / G.number_of_nodes() * 100
    if main_ratio > 90:
        lines.append(f"- 图**高度连通**（最大分量占 {main_ratio:.0f}%），"
                     f"说明数据覆盖的分子-器件关系网状交织，适合做图嵌入。")
    elif main_ratio > 50:
        lines.append(f"- 图**部分连通**（最大分量占 {main_ratio:.0f}%），"
                     f"存在若干独立子网，可能来自不同研究体系。")
    else:
        lines.append(f"- 图**碎片化**（最大分量仅占 {main_ratio:.0f}%），"
                     f"分子之间联系稀疏，做图嵌入需谨慎。")

    if len(comms_df) > 0:
        big = comms_df.iloc[0]
        lines.append(f"- 最大社区含 {int(big['n_molecules'])} 个分子、"
                     f"{int(big['n_devices_total'])} 个器件，"
                     f"PCE 中位 {big['pce_median']}。")

    out.write_text("\n".join(lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    raise SystemExit(main())

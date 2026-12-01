"""从 SAMs_master 生成知识图谱原料（266 个有 SMILES 的分子）。

## 为什么以 InChIKey 为分子主键

master 表里 280 个分子名对应 **266 个 InChIKey**——说明有 14 个是同一结构的
不同写法（如 "Me-4PACz" 与它的 IUPAC 全名）。以 InChIKey 建节点，
图谱里不会出现重复的分子节点；名字作为节点属性保留（便于人读）。

## 节点与边

| 类型 | 数量（实测） | 来源 |
|---|---|---|
| 分子节点 | 266 | InChIKey 去重 |
| 器件节点 | 2,565 | device_id |
| 论文节点 | 360 | paper_id |
| 骨架节点 | 由 RDKit Murcko 骨架生成 | 比 master 的 backbone 字段细 |
| 锚定基团节点 | 5 类 | master 的 anchor 字段 |

边：
    分子 —器件   role（main_SAM / co_adsorbent / …）+ ratio
    器件 —论文   belongs_to
    分子 —骨架   has_scaffold（RDKit Murcko，比字段更可靠）
    分子 —锚定基团 has_anchor
    分子 —分子   tanimoto 相似度 > 0.7

## 为什么骨架用 RDKit 重算

master 的 `backbone` 字段是抽取时按关键词命名的（carbazole / triphenylamine 等），
只有 6 个类别、52.8% 有值。RDKit 的 Murcko 骨架是从结构直接算出的，
无遗漏、无歧义——知识图谱里用它能得到更细的分子家族划分。

## 输出（CSV，可直接导入 Neo4j / kuzu / Gephi）

    kg_ready/
    ├── nodes_molecules.csv      266 行
    ├── nodes_devices.csv        2,565 行
    ├── nodes_papers.csv         360 行
    ├── nodes_scaffolds.csv      Murcko 骨架
    ├── nodes_anchors.csv        5 行
    ├── edges_mol_device.csv     2,710 条
    ├── edges_device_paper.csv   2,565 条
    ├── edges_mol_scaffold.csv   分子→骨架
    ├── edges_mol_anchor.csv     分子→锚定基团
    ├── edges_mol_similar.csv    相似度边
    ├── graph.graphml            完整图（Gephi / networkx 可直接读）
    └── kg_stats.md              图统计报告
"""

from __future__ import annotations

import os

import json
from pathlib import Path

import numpy as np
import pandas as pd

DB = Path(os.environ.get("SAMSX_DB", r"C:\00_lym\project\AI_lab_project\data\sams_db"))
OUT = DB / "05_kg"

# 相似度建边阈值：Tanimoto > 0.7 视为「同族」
SIM_THRESHOLD = 0.70


def _report_same_key_diff_names(m: pd.DataFrame) -> None:
    """报告「同一 InChIKey 对应多个名字」的情况。

    ## 这是上游归并的遗漏

    `SAMs_final.xlsx` 的归并是基于「补 SMILES 之前」的状态做的。
    补算 InChIKey 后发现 8 组实际同结构的分子被记成了不同名字，例如：

        BBYPIKLULJQUEH-UHFFFAOYSA-N:  MeO-4PACz / 36MeOCzC4PA
        DULNXLBKKKRYDO-UHFFFAOYSA-N:  POT-PA / PhPAPT
        HINHOAXLSUHLCR-UHFFFAOYSA-N:  PA / TC

    两种可能：
      ① 确实是同一分子的不同叫法（多数情况）
      ② 结构识别错误导致两个不同分子算出同一 InChIKey（少数）

    图谱层面按 InChIKey 合并是对的（结构相同即同节点），
    但必须把别名记录下来，否则人工看图会困惑。
    """
    if m["inchi_key"].isna().all():
        return
    grp = (m.groupby("inchi_key")["molecule_name"]
           .agg(lambda s: sorted(set(s.astype(str)))))
    multi = grp[grp.apply(len) > 1]
    if len(multi):
        print(f"\n⚠️  {len(multi)} 组「同结构异名」（将在图谱中合并为单节点）:")
        for ik, names in multi.items():
            n_dev = m[m["inchi_key"] == ik]["device_id"].nunique()
            print(f"   {ik[:14]}…  {n_dev:3d} 器件: {', '.join(names)}")
        print()


def _canonicalize_names(m: pd.DataFrame) -> pd.DataFrame:
    """同一 InChIKey 下统一分子名（取器件数最多的那个作为主名）。"""
    m = m.copy()
    mapping: dict[str, str] = {}
    for ik, g in m.groupby("inchi_key"):
        if pd.isna(ik) or str(ik).strip() == "":
            continue
        # 各名字对应的器件数
        cnt = g.groupby("molecule_name")["device_id"].nunique()
        mapping[str(ik)] = str(cnt.idxmax()) if len(cnt) else str(g["molecule_name"].iloc[0])

    def pick(r):
        ik = str(r["inchi_key"])
        return mapping.get(ik, r["molecule_name"])

    m["molecule_name"] = m.apply(pick, axis=1)
    return m


def calc_descriptors(smiles: str) -> dict:
    """从 SMILES 算分子描述符（知识图谱节点属性）。"""
    try:
        from rdkit import Chem
        from rdkit.Chem import Descriptors, rdMolDescriptors
        from rdkit.Chem.Scaffolds import MurckoScaffold
    except ImportError:
        return {}

    m = Chem.MolFromSmiles(str(smiles))
    if m is None:
        return {}

    out = {
        "mw": round(Descriptors.MolWt(m), 2),
        "formula": rdMolDescriptors.CalcMolFormula(m),
        "num_rings": m.GetRingInfo().NumRings(),
        "num_aromatic_rings": rdMolDescriptors.CalcNumAromaticRings(m),
        "num_rotatable": rdMolDescriptors.CalcNumRotatableBonds(m),
        "tpsa": round(Descriptors.TPSA(m), 1),
        "logp": round(Descriptors.MolLogP(m), 2),
        "hbd": rdMolDescriptors.CalcNumHBD(m),
        "hba": rdMolDescriptors.CalcNumHBA(m),
        "heavy_atoms": m.GetNumHeavyAtoms(),
    }
    # Murcko 骨架（分子家族划分依据）
    try:
        scaf = MurckoScaffold.GetScaffoldForMol(m)
        out["scaffold_smiles"] = Chem.MolToSmiles(scaf)
        out["scaffold_key"] = Chem.MolToSmiles(scaf)
    except Exception:  # noqa: BLE001
        out["scaffold_smiles"] = ""
        out["scaffold_key"] = ""
    return out


def _ensure_inchikey(df: pd.DataFrame) -> pd.DataFrame:
    """补算缺失的 InChIKey。

    ## 为什么需要这一步

    SMILES 有三个来源（canonical 匹配 / OPSIN / OCR），但只有 canonical 那条
    带了 InChIKey 字段。另外两个来源只写了 SMILES，导致 71 行（14 个分子）
    的 inchi_key 为空。

    这 14 个分子的 SMILES 都是可解析的，只是没算过 InChIKey。
    不补算的话，它们会以「名字」为键各成一个节点，而实际上
    其中可能有分子已经在库里（只是写法的 inchi_key 有值）。
    """
    from rdkit import Chem
    from rdkit.Chem.inchi import MolToInchiKey

    need = df["inchi_key"].isna() | (df["inchi_key"].astype(str).str.len() <= 10)
    n_fixed = 0
    for i in df.index[need]:
        smi = df.at[i, "smiles"]
        if pd.isna(smi):
            continue
        mol = Chem.MolFromSmiles(str(smi))
        if mol is None:
            continue
        try:
            ik = MolToInchiKey(mol)
        except Exception:  # noqa: BLE001
            ik = ""
        if ik:
            df.at[i, "inchi_key"] = ik
            n_fixed += 1
    print(f"补算 InChIKey: {n_fixed} 行")
    return df


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    master = pd.read_excel(DB / "01_deliverable" / "SAMs_master.xlsx",
                           sheet_name="master")

    # ── 只保留有 SMILES 的记录 ──
    m = master[master["smiles"].notna()].copy()
    print(f"全部记录 {len(master)} → 有 SMILES {len(m)}")

    # ── 补算缺失的 InChIKey（否则 14 个分子会重复建节点） ──
    m = _ensure_inchikey(m)

    # ── 分子节点：按 InChIKey 聚合（无 IK 的用 name 兜底） ──
    m["mol_id"] = m["inchi_key"].where(
        m["inchi_key"].notna() & (m["inchi_key"].astype(str).str.len() > 10),
        "NAME:" + m["molecule_name"].astype(str))
    n_name = m["mol_id"].astype(str).str.startswith("NAME:").sum()
    print(f"分子节点: {m['mol_id'].nunique()}"
          f"（名字 {m['molecule_name'].nunique()} 个"
          + (f"，其中 {n_name} 行无 InChIKey 用名字兜底" if n_name else "") + "）")

    # ── 报告同结构异名的合并（上游归并有遗漏） ──
    _report_same_key_diff_names(m)

    # ── ★ 关键：一个 InChIKey 有多个名字时，用「器件数最多的名字」作主名 ──
    # 否则同一个结构会在图谱里显示出多个「别名」，容易误读为不同分子
    m = _canonicalize_names(m)

    mol_rows = []
    for mol_id, g in m.groupby("mol_id", sort=False):
        first = g.iloc[0]
        d = calc_descriptors(first["smiles"])
        mol_rows.append({
            "mol_id": mol_id,
            "inchi_key": first["inchi_key"] if pd.notna(first["inchi_key"]) else "",
            "name": first["molecule_name"],
            "all_names": " | ".join(sorted(set(g["molecule_name"].astype(str)))),
            "smiles": first["smiles"],
            "anchor": first["anchor"] if first["anchor"] != "unknown" else "",
            "backbone": first["backbone"] if first["backbone"] != "unknown" else "",
            "n_device_records": len(g),
            "n_devices": g["device_id"].nunique(),
            "n_papers": g["paper_id"].nunique(),
            "pce_best": round(g["pce"].max(), 2) if g["pce"].notna().any() else None,
            "pce_median": round(g["pce"].median(), 2) if g["pce"].notna().any() else None,
            **d,
        })
    mol_nodes = pd.DataFrame(mol_rows).sort_values("n_devices", ascending=False)
    mol_nodes.to_csv(OUT / "nodes_molecules.csv", index=False, encoding="utf-8-sig")
    print(f"  → nodes_molecules.csv ({len(mol_nodes)} 行)")

    # ── 器件节点 ──
    dev_nodes = (m.groupby("device_id", sort=False)
                 .agg(paper_id=("paper_id", "first"),
                      doi=("doi", "first"),
                      pce=("pce", "first"),
                      voc=("voc", "first"),
                      jsc=("jsc", "first"),
                      ff=("ff", "first"),
                      area=("area", "first"),
                      arch=("arch", "first"),
                      stack_text=("stack_text", "first"),
                      pvsk_comp=("pvsk_comp", "first"),
                      interface_role=("interface_role", "first"),
                      light_condition=("light_condition", "first"),
                      pce_valid=("pce_valid", "first"),
                      is_best=("is_best", "first"),
                      n_molecules=("mol_id", "nunique"))
                 .reset_index())
    dev_nodes.to_csv(OUT / "nodes_devices.csv", index=False, encoding="utf-8-sig")
    print(f"  → nodes_devices.csv ({len(dev_nodes)} 行)")

    # ── 论文节点 ──
    paper_nodes = (m.groupby("paper_id", sort=False)
                   .agg(doi=("doi", "first"),
                        n_devices=("device_id", "nunique"),
                        n_molecules=("mol_id", "nunique"),
                        pce_best=("pce", "max"))
                   .reset_index())
    paper_nodes.to_csv(OUT / "nodes_papers.csv", index=False, encoding="utf-8-sig")
    print(f"  → nodes_papers.csv ({len(paper_nodes)} 行)")

    # ── 骨架节点 ──
    scaf = mol_nodes[mol_nodes["scaffold_key"].astype(str).str.len() > 0]
    scaf_nodes = (scaf.groupby("scaffold_key")
                  .agg(n_molecules=("mol_id", "nunique"),
                       n_devices=("n_devices", "sum"),
                       example_name=("name", "first"))
                  .reset_index()
                  .rename(columns={"scaffold_key": "scaffold_id"})
                  .sort_values("n_molecules", ascending=False))
    scaf_nodes.to_csv(OUT / "nodes_scaffolds.csv", index=False, encoding="utf-8-sig")
    print(f"  → nodes_scaffolds.csv ({len(scaf_nodes)} 行)")

    # ── 锚定基团节点 ──
    anc = mol_nodes[mol_nodes["anchor"].astype(str).str.len() > 0]
    anc_nodes = (anc.groupby("anchor")
                 .agg(n_molecules=("mol_id", "nunique"),
                      n_devices=("n_devices", "sum"))
                 .reset_index().rename(columns={"anchor": "anchor_id"}))
    anc_nodes.to_csv(OUT / "nodes_anchors.csv", index=False, encoding="utf-8-sig")
    print(f"  → nodes_anchors.csv ({len(anc_nodes)} 行)")

    # ── 边 ──
    # ① 分子—器件
    e_md = m[["mol_id", "device_id", "molecule_name", "role", "ratio",
              "is_primary", "pce", "light_condition", "pce_valid"]].copy()
    e_md.to_csv(OUT / "edges_mol_device.csv", index=False, encoding="utf-8-sig")
    print(f"  → edges_mol_device.csv ({len(e_md)} 条)")

    # ② 器件—论文
    e_dp = dev_nodes[["device_id", "paper_id"]].copy()
    e_dp.to_csv(OUT / "edges_device_paper.csv", index=False, encoding="utf-8-sig")

    # ③ 分子—骨架
    e_ms = scaf[["mol_id", "scaffold_key"]].rename(
        columns={"scaffold_key": "scaffold_id"})
    e_ms.to_csv(OUT / "edges_mol_scaffold.csv", index=False, encoding="utf-8-sig")
    print(f"  → edges_mol_scaffold.csv ({len(e_ms)} 条)")

    # ④ 分子—锚定基团
    e_ma = anc[["mol_id", "anchor"]].rename(columns={"anchor": "anchor_id"})
    e_ma.to_csv(OUT / "edges_mol_anchor.csv", index=False, encoding="utf-8-sig")
    print(f"  → edges_mol_anchor.csv ({len(e_ma)} 条)")

    # ⑤ 分子—分子 相似度（Tanimoto）
    print("计算分子相似度矩阵...")
    e_sim = _similarity_edges(mol_nodes, SIM_THRESHOLD)
    e_sim.to_csv(OUT / "edges_mol_similar.csv", index=False, encoding="utf-8-sig")
    print(f"  → edges_mol_similar.csv ({len(e_sim)} 条，阈值 {SIM_THRESHOLD})")

    # ── GraphML（Gephi / networkx 直接可读） ──
    _export_graphml(mol_nodes, dev_nodes, paper_nodes, scaf_nodes, anc_nodes,
                    e_md, e_dp, e_ms, e_ma, e_sim, OUT / "graph.graphml")

    # ── 统计报告 ──
    _write_stats(mol_nodes, dev_nodes, paper_nodes, scaf_nodes, anc_nodes,
                 e_md, e_dp, e_ms, e_ma, e_sim, OUT / "kg_stats.md")

    print(f"\n输出目录: {OUT}")
    return 0


def _similarity_edges(mol_nodes: pd.DataFrame, thr: float) -> pd.DataFrame:
    """按 Morgan 指纹 Tanimoto 相似度建分子-分子边。"""
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from rdkit import DataStructs

    fps, ids = [], []
    for _, r in mol_nodes.iterrows():
        mol = Chem.MolFromSmiles(str(r["smiles"]))
        if mol is None:
            continue
        fps.append(AllChem.GetMorganFingerprintAsBitVect(mol, 2, nBits=2048))
        ids.append(r["mol_id"])
    if len(fps) < 2:
        return pd.DataFrame(columns=["src_mol_id", "dst_mol_id", "tanimoto"])

    rows = []
    n = len(fps)
    for i in range(n):
        sims = DataStructs.BulkTanimotoSimilarity(fps[i], fps[i + 1:])
        for j, s in enumerate(sims, start=i + 1):
            if s >= thr:
                rows.append({"src_mol_id": ids[i], "dst_mol_id": ids[j],
                             "tanimoto": round(float(s), 3)})
    return pd.DataFrame(rows)


def _export_graphml(mol_nodes, dev_nodes, paper_nodes, scaf_nodes, anc_nodes,
                    e_md, e_dp, e_ms, e_ma, e_sim, out: Path) -> None:
    """导出为 GraphML（Gephi / networkx 通用格式）。"""
    try:
        import networkx as nx
    except ImportError:
        print("  networkx 缺失，跳过 GraphML")
        return

    G = nx.MultiDiGraph()

    for _, r in mol_nodes.iterrows():
        G.add_node(f"mol:{r['mol_id']}", ntype="molecule",
                   label=str(r["name"]), smiles=str(r["smiles"]),
                   n_devices=int(r["n_devices"]),
                   pce_best=float(r["pce_best"]) if pd.notna(r["pce_best"]) else 0.0,
                   mw=float(r["mw"]) if pd.notna(r.get("mw")) else 0.0)
    for _, r in dev_nodes.iterrows():
        G.add_node(f"dev:{r['device_id']}", ntype="device",
                   label=str(r["condition_label"])[:40] if pd.notna(r.get("condition_label")) else "",
                   pce=float(r["pce"]) if pd.notna(r["pce"]) else 0.0,
                   arch=str(r["arch"]))
    for _, r in paper_nodes.iterrows():
        G.add_node(f"paper:{r['paper_id']}", ntype="paper",
                   label=str(r["doi"]), n_devices=int(r["n_devices"]))
    for _, r in scaf_nodes.iterrows():
        G.add_node(f"scaf:{r['scaffold_id']}", ntype="scaffold",
                   label=str(r["scaffold_id"])[:40],
                   n_molecules=int(r["n_molecules"]))
    for _, r in anc_nodes.iterrows():
        G.add_node(f"anc:{r['anchor_id']}", ntype="anchor",
                   label=str(r["anchor_id"]))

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

    nx.write_graphml(G, out)
    print(f"  → graph.graphml（{G.number_of_nodes()} 节点 / {G.number_of_edges()} 边）")


def _write_stats(mol_nodes, dev_nodes, paper_nodes, scaf_nodes, anc_nodes,
                 e_md, e_dp, e_ms, e_ma, e_sim, out: Path) -> None:
    """生成图统计报告。"""
    lines = [
        "# 知识图谱原料统计",
        "",
        "## 节点",
        "",
        "| 类型 | 数量 |",
        "|---|---|",
        f"| 分子（InChIKey 去重） | {len(mol_nodes)} |",
        f"| 器件 | {len(dev_nodes)} |",
        f"| 论文 | {len(paper_nodes)} |",
        f"| Murcko 骨架 | {len(scaf_nodes)} |",
        f"| 锚定基团 | {len(anc_nodes)} |",
        "",
        "## 边",
        "",
        "| 类型 | 数量 |",
        "|---|---|",
        f"| 分子 — 器件 | {len(e_md)} |",
        f"| 器件 — 论文 | {len(e_dp)} |",
        f"| 分子 — 骨架 | {len(e_ms)} |",
        f"| 分子 — 锚定基团 | {len(e_ma)} |",
        f"| 分子 — 分子（相似度） | {len(e_sim)} |",
        "",
        "## 分子层统计",
        "",
        f"- 器件数最多的分子：{mol_nodes.iloc[0]['name']}"
        f"（{int(mol_nodes.iloc[0]['n_devices'])} 个器件）",
        f"- 有 PCE 数据的分子：{mol_nodes['pce_best'].notna().sum()}",
        f"- 骨架数：{len(scaf_nodes)}"
        f"（最大骨架含 {int(scaf_nodes['n_molecules'].max()) if len(scaf_nodes) else 0} 个分子）",
        "",
        "## 规模最大的骨架 Top10",
        "",
        "| 骨架 SMILES | 分子数 | 器件数 | 代表分子 |",
        "|---|---|---|---|",
    ]
    for _, r in scaf_nodes.head(10).iterrows():
        lines.append(f"| `{str(r['scaffold_id'])[:50]}` | {int(r['n_molecules'])} | "
                     f"{int(r['n_devices'])} | {r['example_name']} |")

    lines += [
        "",
        "## 分子器件数 Top 15",
        "",
        "| 分子 | 器件数 | 论文数 | 最高 PCE | 中位 PCE |",
        "|---|---|---|---|---|",
    ]
    for _, r in mol_nodes.head(15).iterrows():
        pb = f"{r['pce_best']:.2f}" if pd.notna(r["pce_best"]) else "—"
        pm = f"{r['pce_median']:.2f}" if pd.notna(r["pce_median"]) else "—"
        lines.append(f"| {r['name']} | {int(r['n_devices'])} | "
                     f"{int(r['n_papers'])} | {pb} | {pm} |")

    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"  → kg_stats.md")


if __name__ == "__main__":
    raise SystemExit(main())

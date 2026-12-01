"""生成 Gephi 导入包（符合 Gephi 的列名约定）。

## Gephi 的导入要求（与普通 CSV 不同）

Gephi 的「导入电子表格」对列名有硬性约定：

**节点表**
    Id        必填，唯一标识（字符串）
    Label     显示名
    （其余列自动识别为属性，数值/字符串都行）

**边表**
    Source    起点 Id（必须与节点表的 Id 对应）
    Target    终点 Id
    Type      有向/无向（Undirected / Directed）
    Weight    边权重（可选，用于线宽）

若列名不是这几个，Gephi 会要求手动映射，多一步操作。
本脚本直接产出正确列名，导入时选「无需映射」。

## 三个导入包

| 包 | 内容 | 用途 |
|---|---|---|
| **A 分子家族图** | 269 分子 + 1,867 相似度边 | 看分子家族结构（主图） |
| B 分子-器件图 | 269 分子 + 2,551 器件 + 2,696 边 | 看器件共享关系（较密） |
| C 完整图 | A + B + 骨架 + 锚定 + 论文 | 全貌（很密，慎用） |

## 编码

Gephi 对 UTF-8 无 BOM 的支持最好。中文列值（如分子名含中文的情况）用
`utf-8`（无 BOM）。若 Gephi 显示乱码，改 `GBK` 重导——本脚本同时生成两种。

## 附带的 Gephi 预置配置

Gephi 的布局参数无法通过 CSV 传递，所以另附一份 `gephi_guide.md`，
写明每一步该点什么、参数填多少（ForceAtlas2 的实测最优值）。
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

# 社区 → 颜色（Gephi 也认的十六进制）
PALETTE = [
    "#4E79A7", "#F28E2B", "#E15759", "#76B7B2", "#59A14F",
    "#EDC948", "#B07AA1", "#FF9DA7", "#9C755F", "#BAB0AC",
    "#8CD17D", "#86BCB6", "#D4A6C8", "#FFBE7D", "#499894",
    "#F1CE63", "#A0CBE8", "#B6992D", "#D37295", "#79706E",
]


def _mol_similarity_edges(mol: pd.DataFrame) -> pd.DataFrame:
    """重算 0.5 阈值的相似度边。"""
    from rdkit import Chem
    from rdkit.Chem import AllChem, DataStructs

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
            if s >= 0.5:
                rows.append({"Source": ids[i], "Target": ids[j],
                             "Type": "Undirected", "Weight": round(float(s), 4)})
    return pd.DataFrame(rows)


def _mol_nodes(mol: pd.DataFrame, metrics: pd.DataFrame) -> pd.DataFrame:
    """分子节点表（Gephi 格式）。"""
    meta = metrics.set_index("mol_id").to_dict("index")
    rows = []
    for _, r in mol.iterrows():
        m = meta.get(r["mol_id"], {})
        comm = int(m.get("community", -1))
        rows.append({
            "Id": r["mol_id"],
            "Label": r["name"],
            # Gephi 认这两列做颜色/大小，但更稳的是自己在 Appearance 里映射
            "Community": comm,
            "Color": PALETTE[comm % len(PALETTE)] if comm >= 0 else "#cccccc",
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


def _write_both_encodings(df: pd.DataFrame, base: Path) -> None:
    """同时写 UTF-8 与 GBK（Gephi 偶发编码问题时的备选）。"""
    df.to_csv(base.with_suffix(".csv"), index=False, encoding="utf-8")
    try:
        df.to_csv(base.parent / (base.name + "_gbk.csv"), index=False,
                  encoding="gb18030")
    except Exception:  # noqa: BLE001
        pass


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)

    mol = pd.read_csv(KG / "nodes_molecules.csv")
    metrics = pd.read_csv(AN / "node_metrics.csv")
    print(f"分子: {len(mol)}")

    # ══ 包 A：分子家族图 ══
    print("\n[包 A] 分子家族图")
    nodes_a = _mol_nodes(mol, metrics)
    edges_a = _mol_similarity_edges(mol)
    d = OUT / "A_molecular_families"
    d.mkdir(exist_ok=True)
    _write_both_encodings(nodes_a, d / "nodes")
    _write_both_encodings(edges_a, d / "edges")
    print(f"  {len(nodes_a)} 节点 / {len(edges_a)} 边")

    # ══ 包 B：分子-器件二分图 ══
    print("\n[包 B] 分子-器件二分图")
    dev = pd.read_csv(KG / "nodes_devices.csv")
    e_md = pd.read_csv(KG / "edges_mol_device.csv")

    nodes_m = nodes_a.copy()
    nodes_m["Node_type"] = "Molecule"
    dev_rows = []
    for _, r in dev.iterrows():
        dev_rows.append({
            "Id": r["device_id"],
            "Label": str(r.get("condition_label") or "")[:40],
            "Node_type": "Device",
            "Community": -1,
            "Color": "#1f77b4",
            "N_devices": 1,
            "N_papers": 1,
            "PCE_best": round(float(r["pce"]), 2) if pd.notna(r["pce"]) else "",
            "PCE_median": "",
            "MW": "",
            "Formula": "",
            "Anchor": "",
            "Backbone": "",
            "Num_rings": "",
            "LogP": "",
            "SMILES": "",
            "Scaffold": "",
        })
    nodes_b = pd.concat([nodes_m, pd.DataFrame(dev_rows)], ignore_index=True)

    edges_b = pd.DataFrame([
        {"Source": r["mol_id"], "Target": r["device_id"],
         "Type": "Undirected", "Weight": 1.0}
        for _, r in e_md.iterrows()
    ])
    d = OUT / "B_molecule_device"
    d.mkdir(exist_ok=True)
    _write_both_encodings(nodes_b, d / "nodes")
    _write_both_encodings(edges_b, d / "edges")
    print(f"  {len(nodes_b)} 节点 / {len(edges_b)} 边")

    # ══ 包 C：完整图（分子+器件+骨架+锚定+论文）══
    print("\n[包 C] 完整多层图")
    scaf = pd.read_csv(KG / "nodes_scaffolds.csv")
    anc = pd.read_csv(KG / "nodes_anchors.csv")
    pap = pd.read_csv(KG / "nodes_papers.csv")
    e_dp = pd.read_csv(KG / "edges_device_paper.csv")
    e_ms = pd.read_csv(KG / "edges_mol_scaffold.csv")
    e_ma = pd.read_csv(KG / "edges_mol_anchor.csv")

    extra_nodes = []
    for _, r in scaf.iterrows():
        extra_nodes.append({"Id": f"scaf:{r['scaffold_id']}",
                            "Label": str(r["scaffold_id"])[:40],
                            "Node_type": "Scaffold", "Community": -1,
                            "Color": "#8c8c8c", "N_devices": int(r["n_devices"]),
                            "N_papers": "", "PCE_best": "", "PCE_median": "",
                            "MW": "", "Formula": "", "Anchor": "", "Backbone": "",
                            "Num_rings": "", "LogP": "", "SMILES": "",
                            "Scaffold": ""})
    for _, r in anc.iterrows():
        extra_nodes.append({"Id": f"anc:{r['anchor_id']}",
                            "Label": str(r["anchor_id"]),
                            "Node_type": "Anchor", "Community": -1,
                            "Color": "#e377c2", "N_devices": int(r["n_devices"]),
                            "N_papers": "", "PCE_best": "", "PCE_median": "",
                            "MW": "", "Formula": "", "Anchor": "", "Backbone": "",
                            "Num_rings": "", "LogP": "", "SMILES": "",
                            "Scaffold": ""})
    for _, r in pap.iterrows():
        extra_nodes.append({"Id": f"paper:{r['paper_id']}",
                            "Label": str(r["doi"]),
                            "Node_type": "Paper", "Community": -1,
                            "Color": "#c7c7c7", "N_devices": int(r["n_devices"]),
                            "N_papers": 1, "PCE_best": "", "PCE_median": "",
                            "MW": "", "Formula": "", "Anchor": "", "Backbone": "",
                            "Num_rings": "", "LogP": "", "SMILES": "",
                            "Scaffold": ""})

    nodes_b2 = nodes_b.copy()
    nodes_b2.loc[nodes_b2["Node_type"] == "Device", "Label"] = \
        nodes_b2.loc[nodes_b2["Node_type"] == "Device", "Id"].str[-24:]
    nodes_c = pd.concat([nodes_b2, pd.DataFrame(extra_nodes)], ignore_index=True)

    e_extra = []
    for _, r in e_ms.iterrows():
        e_extra.append({"Source": r["mol_id"],
                        "Target": f"scaf:{r['scaffold_id']}",
                        "Type": "Undirected", "Weight": 0.5})
    for _, r in e_ma.iterrows():
        e_extra.append({"Source": r["mol_id"],
                        "Target": f"anc:{r['anchor_id']}",
                        "Type": "Undirected", "Weight": 0.5})
    for _, r in e_dp.iterrows():
        e_extra.append({"Source": r["device_id"],
                        "Target": f"paper:{r['paper_id']}",
                        "Type": "Undirected", "Weight": 0.3})
    edges_c = pd.concat([edges_b, pd.DataFrame(e_extra)], ignore_index=True)

    d = OUT / "C_full_multilayer"
    d.mkdir(exist_ok=True)
    _write_both_encodings(nodes_c, d / "nodes")
    _write_both_encodings(edges_c, d / "edges")
    print(f"  {len(nodes_c)} 节点 / {len(edges_c)} 边")

    # ══ 指南 ══
    _write_guide(OUT / "gephi_guide.md", len(nodes_a), len(edges_a))

    print(f"\n输出目录: {OUT}")
    for sub in ("A_molecular_families", "B_molecule_device", "C_full_multilayer"):
        files = list((OUT / sub).glob("*.csv"))
        print(f"  {sub}/: {', '.join(f.name for f in files)}")
    return 0


def _write_guide(out: Path, n_nodes: int, n_edges: int) -> None:
    guide = f"""# Gephi 导入与出图指南

> 数据：`A_molecular_families/`（{n_nodes} 个分子，{n_edges} 条相似度边）
> 目标：把这个图在 Gephi 里画成可投稿的样子

---

## 一、安装

下载 **Gephi 0.10.1**（稳定版）：https://gephi.org/users/download/

Windows 装完直接双击 `Gephi.exe`。首次启动会问 JVM 内存，**设为 2048 MB**
（269 节点很小，默认 512 MB 也够，但设大点流畅）。

---

## 二、导入数据（关键：列名已对齐，无需手动映射）

1. `文件 → 导入电子表格`
2. 选 `A_molecular_families/nodes.csv`
3. 导入设置窗口：
   - **分隔符**：Comma（默认）
   - **导入为**：`节点表`（Nodes table）← 必须选这个
   - **字符集**：UTF-8
   - 点「下一步」
   - 列类型：`Id` 应为 **String**（不是 Integer）；`N_devices` 选 Integer；
     `PCE_best` / `PCE_median` / `MW` / `LogP` 选 Double；其余默认
   - 点「完成」
4. 弹出「是否现在导入边表」→ 选**是**
5. 选 `A_molecular_families/edges.csv`
   - **导入为**：`边表`（Edges table）
   - `Source` / `Target` 应为 String
   - `Weight` 选 Double
   - `Type` 列会自动识别为 Undirected
6. 完成

> ⚠️ 若中文乱码：改用同目录的 `nodes_gbk.csv` / `edges_gbk.csv`，
> 字符集选 GB18030。

---

## 三、布局（这是出图质量的关键）

### 主布局：ForceAtlas2

`左下角布局面板 → ForceAtlas2`，参数按下面填：

| 参数 | 值 | 作用 |
|---|---|---|
| **Scaling（缩放）** | **25** | 节点间距。太小挤一起，太大散开 |
| **Stronger Gravity** | 勾选 | 防止孤立节点飞出 |
| **Gravity（重力）** | **1.5** | 拉回中心 |
| **Attraction Distribution** | 勾选 | 大节点吸引更多连接 |
| **Adjust by Sizes** | 勾选 | 大节点间距更大 |
| **LinLog mode** | **勾选** | **关键**：让社区分得更开 |
| **Prevent Overlap** | 勾选 | 防重叠 |
| **Dissuade Hubs** | **不勾**（hub 是特征，不该抑制） | |
| **Edge Weight Influence** | **0.2** | 相似度对布局影响别太大 |

点「运行」→ 等 1000–2000 次迭代（约 20–40 秒）→ 点「停止」。

### 微调：Nooverlap

布局稳定后再跑一次防重叠：
`布局 → Nooverlap`（参数默认即可，运行约 100 次）

---

## 四、外观（Appearance 面板，左上角）

### 4.1 节点颜色 = 家族

`Appearance → 节点 → 颜色 → 分区（Partition）`
选 `Community` 列 → 点「应用」

Gephi 会自动分配调色板。若想用我们的配色：
先点「调色板」图标，把下面 20 色粘进去（每行一个）：
```
{"\n".join(PALETTE)}
```

### 4.2 节点大小 = 器件数

`Appearance → 节点 → 大小 → 排序（Ranking）`
选 `N_devices` 列 → 最小 **8**，最大 **60** → 应用

### 4.3 边粗细 = 相似度

`Appearance → 边 → 大小 → 排序`
选 `Weight` 列 → 最小 **0.2**，最大 **3** → 应用

### 4.4 边颜色

`Appearance → 边 → 颜色 → 分区` 选 `Type` → 全部灰色（#cccccc）

---

## 五、标签（只有大分子才显示，避免糊成一团）

1. 底部工具栏点 **T** 图标（显示标签）
2. 打开 `概览 → 左上角「显示节点标签」`
3. **关键**：只标大节点
   `Appearance → 节点 → 颜色/大小` 旁边的「标签」按钮
   或在 `数据资料` 面板筛选 `N_devices >= 20` 后单独设置

实际做法：`过滤（Filters）→ 属性 → 范围` 选 `N_devices ≥ 20`，
只对筛选结果开标签。

---

## 六、导出

### 位图（放报告）

`预览（Preview）→ 调整到满意 → 左下「导出 SVG/PDF/PNG」`
- 选 **PNG**，宽度 **3000 px**（300 DPI × 10 英寸）
- 勾选「透明背景」若需叠在别处

### 矢量（投稿）

同路径选 **PDF** 或 **SVG**，分辨率设为 1.0（矢量本身无损）

### 导出工程（便于以后改）

`文件 → 保存`，存为 `.gephi` 文件。重新打开保留所有布局和样式。

---

## 七、推荐的三种出图风格

### 风格 1：标准家族图（推荐主图）

- ForceAtlas2：Scaling 25，LinLog ✅
- 节点色 = Community，大小 = N_devices
- 边：灰色，透明度 15%，粗细 0.2–3
- 只标 N_devices ≥ 20 的分子名
- 白底，无边框

### 风格 2：时间演化（按论文数）

- 节点色 = `N_papers`（连续色阶 蓝→红）
- 大小 = `N_devices`
- 能看出哪些分子是"老牌"（多篇论文验证）vs"新秀"（单篇）

### 风格 3：性能热图

- 节点色 = `PCE_best`（连续色阶）
- 大小 = `N_devices`
- 能看出哪个家族的性能高

配色：`Appearance → 颜色 → 排序 → PCE_best`，
调色板选 Gephi 自带的「RdYlGn」或「Blues」

---

## 八、常见问题

| 现象 | 原因 | 解法 |
|---|---|---|
| 导入时列类型全是 String | Gephi 没识别成数值 | 手动改成 Double/Integer |
| 图是一团球 | 没勾 LinLog | 勾上 `LinLog mode` 重跑 |
| 孤立节点飞很远 | 重力太小 | Gravity 调到 2.0–3.0 |
| 中文乱码 | 编码问题 | 用 `_gbk.csv` |
| 边太密看不清 | 边太多 | 过滤 `Weight ≥ 0.6` 只留强边 |
| 导出 PDF 太大 | 节点是位图 | 用 SVG，或在预览里降级 |

---

## 九、包 B 和包 C 的用法

### 包 B（分子-器件二分图）

**用途**：看哪些器件共享同一批分子（复合 SAM 的共现关系）

导入法同上，节点表有 `Node_type` 列（Molecule / Device）。
- 节点色按 `Node_type` 分区（分子红、器件蓝）
- 布局用 **Fruchterman Reingold** 或 **OpenORD**（比 ForceAtlas2 更适合二分图）
- 器件节点设小（4–6 px），分子节点设大（8–60 px）

⚠️ 2,820 节点较密，建议先用过滤 `N_devices ≥ 10` 只留热门分子。

### 包 C（完整多层图）

**用途**：全貌概览，看四类节点（分子/器件/论文/骨架/锚定）的关系

⚠️ 5,700+ 节点，Gephi 会很慢。**不推荐日常使用**，
只在需要说明"数据层次"时用，且先过滤到子集。

---

## 十、一步到位的懒人方案

如果只是想快速出图、不想调参数，直接用我们已经生成的：

| 文件 | 说明 |
|---|---|
| `07_viz/kg_network_300dpi.png` | matplotlib + ForceAtlas2，可直接用 |
| `07_viz/kg_network.pdf` | 矢量版，投稿用 |
| `07_viz/kg_interactive.html` | 交互式，浏览器打开 |

Gephi 的价值在于**实时调参 + 尝试不同布局算法**。
"""
    out.write_text(guide, encoding="utf-8")
    print(f"\n指南: {out}")


if __name__ == "__main__":
    raise SystemExit(main())

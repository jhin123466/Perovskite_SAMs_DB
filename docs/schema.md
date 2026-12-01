# 字段字典

> 对应文件：`data/sams269_master.csv`（2,696 行 × 30 列）、
> `data/sams269_molecules.csv`（269 行 × 24 列）、`data/kg/*.csv`

---

## 一、`sams269_master.csv` — 分子 × 器件主表

一行 = 一个分子在一个器件中的一次出现。复合 SAM 器件会出现多行（每个分子一行），
它们共享同一个 `device_id`，因此共享同一份器件性能数据。

### 分子

| 列 | 类型 | 说明 |
|---|---|---|
| `row_id` | int | 行号（主表内唯一） |
| `mol_id` | str | **结构主键**（= InChIKey；缺失时 `NAME:<分子名>`），与 `data/kg/nodes_molecules.csv` 对齐 |
| `molecule_name` | str | 文献中的写法，**不做规范化**（保留原样以便回溯） |
| `smiles` | str | 标准 SMILES（本子集中 100 % 有值） |
| `inchi_key` | str | InChIKey，跨论文归并同一结构的依据 |
| `anchor` | enum | 锚定基团：`phosphonic_acid` / `carboxylic_acid` / `sulfonic_acid` / `thiol` / `silane` / `boronic_acid` / `catechol` / `unknown` |
| `backbone` | enum | 骨架类别（`carbazole` / `triphenylamine` / …，约 53 % 有值） |
| `molecule_key` | str | 抽取阶段的小写内部键（**非结构标识**，跨论文不安全，勿用于归并） |

### 分子 × 器件关联

| 列 | 类型 | 说明 |
|---|---|---|
| `role` | enum | 该分子在该器件中的角色：`main_SAM` / `co_adsorbent` / `interlayer` / `additive` / `passivation` |
| `ratio` | str | 复合 SAM 的配比（如 `1:1`），非复合器件为空 |
| `is_primary` | bool | 是否主分子 |
| `device_id` | str | 器件主键，格式 `<paper_id>:<doi>:<source>:<block>:<row>` |

### 器件性能

| 列 | 类型 | 单位 | 完整率 |
|---|---|---|---|
| `pce` | float | % | 97.4 % |
| `voc` | float | V | 74.1 % |
| `jsc` | float | mA cm⁻² | 69.9 % |
| `ff` | float | % | 71.8 % |
| `area` | float | cm² | 33.2 % |

> **Voc 与器件尺度**：`voc > 3 V` 的 34 条记录是串联组件（mini-module），
> 电压随串联片数增大，全部带 `area`（中位 14.4 cm²）。做单电池统计时
> 加 `voc <= 3` 或 `area <= 1` 过滤；做组件统计时反过来只看 `area > 1`。

### 器件条件

| 列 | 类型 | 说明 |
|---|---|---|
| `arch` | enum | `nip` / `pin` / `unknown` |
| `stack_text` | str | 完整堆叠结构，如 `ITO/SAM/perovskite/C60/BCP/Ag` |
| `pvsk_comp` | str | 钙钛矿组分 |
| `interface_role` | enum | 该层的作用：`HTL` / `ETL` / `passivation` / `unknown` |
| `light_condition` | enum | `AM1.5`（明示）/ `unknown`（按惯例为 AM1.5）/ `indoor_led` / `tandem`。**统计前必须过滤** |
| `is_best` | bool | 是否该论文的 champion 器件 |

### 溯源

| 列 | 说明 |
|---|---|
| `paper_id` | 论文目录名（DOI 变形，如 `10.1038_s41586-025-09333-z`） |
| `doi` | 标准 DOI（100 % 有值） |
| `condition_label` | 原文对该条件的描述（如 `reverse scan (best)`） |
| `evidence_quote` | **原文引文**，该条数据的出处句（中位 117 字符，最长 484） |

### 质量标记

| 列 | 说明 |
|---|---|
| `pce_valid` | PCE 是否物理合理（本子集 96.0 % 为 `True`） |
| `pce_issue` | 不合格原因，空 = 合格 |
| `quote_verified` | 引文是否在原文中匹配上（本子集 100 % `True`） |

---

## 二、`sams269_molecules.csv` — 分子聚合表

一行 = 一个结构（InChIKey）。器件数与性能由主表聚合而来，结构描述符由 RDKit 重算。

| 列 | 说明 |
|---|---|
| `mol_id` / `inchi_key` | 结构主键 |
| `name` | 主名（取器件数最多的写法） |
| `all_names` | 该结构在文献中的全部写法，` \| ` 分隔 |
| `smiles` | 标准 SMILES |
| `anchor` / `backbone` | 同主表，空 = 未识别 |
| `n_device_records` / `n_devices` / `n_papers` | 记录数 / 器件数 / 论文数 |
| `pce_best` / `pce_median` | 最高 / 中位 PCE（%），**未过滤光照条件**，分析时请回主表按 `light_condition` 过滤 |
| `mw` | 分子量（RDKit 重算） |
| `formula` | 分子式 |
| `num_rings` / `num_aromatic_rings` / `num_rotatable` | 环数 / 芳环数 / 可旋转键数 |
| `tpsa` / `logp` / `hbd` / `hba` / `heavy_atoms` | 拓扑极性表面积 / LogP / 氢键给体 / 受体 / 重原子数 |
| `scaffold_smiles` / `scaffold_key` | RDKit Murcko 骨架（比 `backbone` 字段细，用于分子家族划分） |

---

## 三、`data/kg/` — 知识图谱

节点表与边表可直接导入 Neo4j / kuzu / Gephi；`graph.graphml` 为完整图。

### 节点

| 文件 | 行数 | 主键 | 说明 |
|---|---|---|---|
| `nodes_molecules.csv` | 269 | `mol_id` | 分子节点（含描述符） |
| `nodes_devices.csv` | 2,551 | `device_id` | 器件节点 |
| `nodes_papers.csv` | 359 | `paper_id` | 论文节点 |
| `nodes_scaffolds.csv` | 114 | `scaffold_key` | Murcko 骨架节点 |
| `nodes_anchors.csv` | 5 | `anchor_id` | 锚定基团节点 |

### 边

| 文件 | 条数 | 语义 |
|---|---|---|
| `edges_mol_device.csv` | 2,696 | 分子 → 器件，属性 `role` / `ratio` / `is_primary` |
| `edges_device_paper.csv` | 2,551 | 器件 → 论文，`belongs_to` |
| `edges_mol_scaffold.csv` | 256 | 分子 → 骨架，`has_scaffold` |
| `edges_mol_anchor.csv` | 197 | 分子 → 锚定基团，`has_anchor` |
| `edges_mol_similar.csv` | 234 | 分子 → 分子，Tanimoto 相似度 > 0.7 |

节点 ID 前缀约定：`mol:` / `dev:` / `pap:` / `scf:` / `anc:`。

---

## 四、`data/reports/`

| 文件 | 内容 |
|---|---|
| `kg_stats.md` | 图谱规模统计 |
| `graph_stats.md` | 社区数（56 个分子家族）、枢纽分子、中介中心性 |
| `communities.csv` / `hubs.csv` / `node_metrics.csv` | 上述分析的明细 |
| `exclusion_log.csv` | 定稿时被剔除的记录及理由 |
| `light_fix_log.csv` | 光照条件被修正的记录及依据 |

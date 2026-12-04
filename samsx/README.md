# samsx/ —— 抽取与后处理工具链

唯一入口：`python -m samsx.cli <子命令>`。所有路径与阈值集中在 `config.py`。

## 子命令

| 命令 | 花钱 | 做什么 |
|---|---|---|
| `scan` | 否 | 语料探测 + SI 混合挂载 → 论文清单 `L1_corpus.jsonl` |
| `extract` | **是** | 切块 → LLM 路由 → LLM 抽取（每条强制带原文引文与行号） |
| `build` | 否 | 五层归并建库 + 四道闸门（证据回查 / RDKit 重算 / 区间 / PCE 自洽） |
| `run` | 是 | `scan` + `extract` + `build` |
| `stats` | 否 | 看某一层 |
| `figures` | 否 | 分子名 ↔ 论文结构图索引 |
| `post` | 否 | 按依赖顺序跑完下面全部后处理阶段（`--skip a,b` 跳过） |
| `annotate` | 否 | 光照条件标注 + 列错位/异常值标记 |
| `fix-light` | 否 | 论文级光照条件补判 |
| `fill-smiles` | 否 | 结构补全 ①：旧 canonical 库名字精确匹配 |
| `opsin` | 否 | 结构补全 ②：OPSIN 解析 IUPAC 名（需 JDK + `opsin.jar`） |
| `merge` | 否 | 按 InChIKey 归并同一结构的多种写法 |
| `master` | 否 | ★ 全量主表 `SAMs_master.xlsx` |
| `kg` | 否 | 知识图谱节点/边 + `graph.graphml` |
| `analyze` | 否 | 连通性 / 中心性 / Louvain 社区 |
| `viz` | 否 | 可视化：`--only static\|interactive\|pyvis` |
| `gephi` | 否 | Gephi 导出：`--only gexf\|packs` |

`viz` / `gephi` 另接受 `--kg` `--analysis` `--out`，可直接指向仓库里的
`data/kg` 与 `data/reports`（不需要 `SAMSX_DB`）。

## 模块

| 模块 | 职责 |
|---|---|
| `config.py` | **唯一**的路径/模型/阈值配置；12 个 `SAMSX_*` 环境变量 + `.samsx.env` |
| `corpus.py` | 两套 MinerU 语料布局统一成 `Paper`，SI 回挂 |
| `segment.py` | 证据块切分，每块带原文行号 |
| `llm.py` | LLM 调用封装：限速、重试、JSON 兜底、mock 模式 |
| `extract.py` | 三个 agent（router / mol / device）的提示词与解析 |
| `validate.py` | 闸门 ①–④：证据回查、RDKit 重算、物理量区间、PCE 自洽 |
| `reconcile.py` | 闸门 ⑤：实体归并（InChIKey → 骨架段 → 归一化名） |
| `components.py` | L4 成分关联：器件 × 分子多对多，`role` 住在这里 |
| `devices.py` | L3 器件记录 + 条件维度归一化 |
| `build.py` | 五层建库、sqlite/xlsx 导出、对账 |
| `parallel.py` | 论文级并发 + 多 key 轮询 |
| `diff.py` | 与旧 canonical 库对账（overlap / new / dropped） |
| `molfigure.py` `figindex.py` `contlist.py` | 论文结构图索引（两套后端） |
| `molsim.py` | Morgan 指纹 + Tanimoto 相似度边（**全项目唯一实现**） |
| `annotate_devices.py` `fix_light_by_paper.py` | 光照条件 |
| `fill_smiles.py` `opsin_iupac.py` `merge_by_inchikey.py` | 结构补全与归并 |
| `build_master_table.py` `build_kg_ready.py` `analyze_kg.py` | 主表、知识图谱、图分析 |
| `viz_kg.py` | 一张图三种输出：静态 PNG+PDF / ECharts 交互 / pyvis |
| `gephi.py` | GEXF（带布局）+ 三个 CSV 导入包 |

`viz_kg_static.py`、`viz_kg_interactive.py`、`make_gephi_pack.py`、
`make_gephi_gexf.py` 是 3 行转发 shim，只为让旧命令继续可用。

## 配置

```bash
cp env.example .samsx.env    # 按机器改；不写也能跑，默认落 workdir/
```

`samsx/config.py` 是唯一需要看路径的地方，其他模块一律 `from . import config`。

## 依赖

`requirements.txt`。外部工具：OPSIN（Java）、MinerU（仅重新转换语料时需要）。

## 测试

见 [`tests/README.md`](../tests/README.md)。

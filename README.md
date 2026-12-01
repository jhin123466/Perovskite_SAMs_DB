# Perovskite SAM Database

**A structure-resolved, evidence-anchored database of self-assembled monolayer (SAM) molecules
and their photovoltaic device performance, extracted from 441 perovskite solar cell papers.**

> 269 molecules with structures · 2,696 molecule–device records · 2,551 devices · 359 papers
> 100 % of records carry the original sentence they came from

| | |
|---|---|
| **Release subset** | 269 molecules (SMILES-resolved) / 2,696 records / 2,551 devices / 359 papers |
| **Full table** | 606 molecule names / 3,909 records / 3,421 devices / 394 papers |
| **Corpus** | 441 papers (302 with supporting information) → 43,714 evidence blocks, 79,816 table rows |
| **Evidence check** | 100 % (every row's quote is fuzzy-matched back to the source text) |
| **Method** | LLM reads and transcribes; **all deterministic decisions are made by code** |

中文说明见下方各节；方法学全文：[`docs/方法学_最终版_20261127.md`](docs/方法学_最终版_20261127.md)；
开发过程复盘（为什么这么设计、踩过哪些坑）：[`docs/SAMs数据提取工作流复盘_20261127.md`](docs/SAMs数据提取工作流复盘_20261127.md)。

---

## 1. 「269」是什么意思

主表里共有 **606 个分子名**，但其中相当一部分是文献里的代号（`SAM-X`、`HTM-2` 之类），
既查不到结构，也无法参与任何结构–性能建模。**269 是"有结构"的那部分**：

```
SAMS_master（全量）            3,909 行 / 606 分子名
   │  只保留 smiles 非空
   ▼
                               2,696 行
   │  补算 71 行缺失的 InChIKey（RDKit，与抽取时同一算法）
   │  按 InChIKey 归并同一结构的多种写法
   ▼
269 个结构 / 277 个名字 / 2,551 个器件 / 359 篇论文 / 2,696 条记录
```

同一分子可能有多个名字（`Me-4PACz` 与它的 IUPAC 全名就是同一结构），
归并后**以 InChIKey 为主键**，名字只作为属性保留。这 269 个结构覆盖了全量主表
**69 % 的记录**，剩下 31 % 是无结构的代号分子。

生成逻辑：`scripts/make_release_subset.py`；口径核对：`data/release_manifest.json`。

---

## 2. 数据长什么样

`data/sams269_master.csv` 一行 = **一个分子 × 一个器件**（30 列 = 原始 29 列 + `mol_id`）：

| 组 | 列 | 说明 |
|---|---|---|
| 分子 | `molecule_name` `smiles` `inchi_key` | 文献写法 / 标准 SMILES / 结构哈希 |
| | `anchor` `backbone` | 锚定基团（膦酸/羧酸/…）、骨架（咔唑/三苯胺/…） |
| 关联 | `role` `ratio` `is_primary` | 该分子在该器件中的角色：`main_SAM` / `co_adsorbent` / `interlayer` / `additive` / `passivation` |
| 性能 | `pce` `voc` `jsc` `ff` `area` | % / V / mA cm⁻² / % / cm² |
| 器件 | `arch` `stack_text` `pvsk_comp` `interface_role` `light_condition` `is_best` | nip/pin、完整堆叠、钙钛矿组分、HTL/ETL、`AM1.5`/`indoor_led`/`tandem`/`unknown`、是否 champion |
| 溯源 | `paper_id` `doi` `condition_label` `evidence_quote` | **原文引文**（该条数据的出处） |
| 质量 | `pce_valid` `pce_issue` `quote_verified` | 物理合理性 / 不合格原因 / 引文是否回查通过 |

完整字段字典（含知识图谱节点/边结构）：[`docs/schema.md`](docs/schema.md)。

### 三个必须知道的口径

1. **`role` 是「分子 × 器件」的属性，不是分子的属性。**
   同一分子在纯器件里是 `main_SAM`，在复合器件里可能是 `co_adsorbent`
   （例如甘氨酸）。器件性能只存一份，复合器件的主 SAM 与共吸附剂看到的是同一份 PCE。
2. **`light_condition` 必须过滤。** 室内光器件（`indoor_led`）中位 PCE 39 %，
   叠层（`tandem`）29 %，标准光照 20 %。混在一起统计会被室内光拉高。
3. **表里有组件（mini-module）数据。** 34 条记录的 Voc 超过 3 V（最高 21.7 V），
   这不是错误——它们是串联组件，电压随串联片数增长，且全部带 `area`（中位 14.4 cm²）。
   做**单电池**统计时应加 `voc <= 3` 或 `area <= 1`。
4. **不是所有条目都是 SAM。** 269 个结构里 2,195 条记录锚定基团为膦酸、
   169 条为羧酸（合计 88 %），其余是锚定基团未知（323 条）或含硫/硅烷/磺酸（9 条）；
   `role` 里也有 106 条 `interlayer`、36 条 `additive`、21 条 `passivation`。
   做「SAM 分子」统计时应同时限定 `anchor` 与 `role`。

---

## 3. 仓库结构

```
Perovskite_SAMs_DB/
├── data/
│   ├── sams269_master.csv       ★ 发布主表 2,696 行 × 29 列
│   ├── sams269_molecules.csv    ★ 269 分子聚合表（含 RDKit 描述符）
│   ├── sams_full_master.csv       全量主表 3,909 行（无结构的记录也在，供追溯）
│   ├── release_manifest.json      口径与数字（自动生成，便于核对）
│   ├── kg/                        知识图谱节点/边 CSV + graph.graphml
│   └── reports/                   图分析、剔除日志、光照修正日志
├── samsx/                      抽取工具链（Python 包，可独立运行）
├── scripts/
│   ├── make_release_subset.py  从全量主表生成 269 子集
│   └── run_pipeline.sh         复现顺序（每步做什么、花不花钱）
├── tests/test_corpus.py        35 条断言的回归测试（不需要 API key）
├── docs/                       方法学 / 复盘 / 语料接手指南 / 字段字典
├── viz/                        交互式知识图谱（浏览器打开 kg_interactive.html）
└── examples/quickstart.py      5 分钟上手
```

---

## 4. 快速上手

```bash
pip install pandas openpyxl rdkit duckdb networkx matplotlib
```

```python
import pandas as pd

m = pd.read_csv("data/sams269_master.csv")

# 只看标准光照 + PCE 物理合理
ok = m[m["pce_valid"] & m["light_condition"].isin(["AM1.5", "unknown"])]

# 分子排名（按器件数）
rank = (ok.groupby("molecule_name")
          .agg(n_devices=("device_id", "nunique"),
               pce_best=("pce", "max"),
               pce_median=("pce", "median"))
          .sort_values("n_devices", ascending=False))
print(rank.head(10))
```

现成结论（**已过滤光照 + `pce_valid`**，即 `examples/quickstart.py` 的输出）：

| 分子 | 器件数 | 最高 PCE | 中位 PCE |
|---|---|---|---|
| Me-4PACz | 446 | 32.77 | 23.10 |
| 2PACz | 307 | 32.60 | 20.05 |
| MeO-2PACz | 271 | 28.80 | 22.46 |
| 4PACz | 137 | 28.59 | 20.77 |
| 4PADCB | 74 | 27.01 | 22.20 |

复合体系（标准光照，器件数 ≥2）：

| 组合 | 器件数 | 中位 PCE |
|---|---|---|
| GSH + Me-4PACz | 3 | 25.55 |
| ABT + Me-4PACz | 4 | 25.38 |
| Me-4PACz + TDCA | 5 | 25.36 |
| 2PACz + 3-UA | 6 | 25.07 |
| FBA + Me-4PACz | 6 | 24.84 |

对照：纯 Me-4PACz 中位 23.10 %。

更多用法（复合 SAM 组合对比、结构描述符、溯源到原文）：[`examples/quickstart.py`](examples/quickstart.py)。

---

## 5. 这条流水线怎么工作

核心原则只有一句：**LLM 只读文本、只抄原文；所有需要精确的判定交给代码。**

| 谁做 | 做什么 | 例子 |
|---|---|---|
| LLM | 读懂段落，抄出原文写了什么 | 「这段写 o-PY，面积 0.09 cm²，PCE 17.6 %」 |
| 代码 | 一切精确判定 | 分子量用 RDKit 重算；PCE 是否等于 Voc×Jsc×FF；两个名字是否同一结构 |

```
441 篇 PDF ──MinerU──▶ markdown + content_list + 图注/组图
   │
   ├─ ① 切块     43,714 个证据块，每块带原文行号
   ├─ ② 路由     LLM 二元判断「有没有分子/器件」，过滤约 60 % 无关块
   ├─ ③ 抽取     LLM 抄写 + 强制给出原文引文（禁止从名字反推结构）
   ├─ ④ 五道闸门  纯代码，不过即丢弃或打标
   └─ ⑤ 建库     归并 → 成分关联 → 聚合 → 主表
```

五道闸门：

| 闸门 | 判据 | 不过会怎样 |
|---|---|---|
| ① 证据回查 | 引文与原文模糊匹配 ≥ 0.90 | **整条丢弃** |
| ② RDKit 重算 | 分子量 / 分子式 / InChIKey 全部重算 | 算不出就留空 |
| ③ 物理量区间 | PCE 0–100 / Voc 0–3 / Jsc 0–60 / FF 0–100 | 打 flag |
| ④ PCE 自洽 | Voc×Jsc×FF 与报告值偏差 > 15 % | 打 flag |
| ⑤ InChIKey 归并 | 只按结构哈希合并，名字相似度不作依据 | 不合并 |

第 ① 道最有效：器件记录过闸后回查通过率 **100 %**。

### 结构（SMILES）从哪来

抽取时刻意**禁止从名字反推结构**（历史事故：`1PATAT-C3` 名字与结构错配、
`3Ph-4PACz` 存成磷酸二酯中间体，两者都逃过了人工审核）。结构靠三级补齐：

| 级别 | 方法 | 补上 | 可靠性 |
|---|---|---|---|
| ① | 名字精确匹配已有 canonical 库 | 289 | 最高（RDKit 分子量全部复算通过） |
| ② | **OPSIN** 解析 IUPAC 全名（确定性解析器，非 AI） | 315 | 高 |
| ③ | MolParser 从论文组图 OCR | 16 | 中（带置信度，可看图核） |

三道安全闸门：置信度 ≥0.85 / RDKit 物理检查（MW 150–2000、非聚合物）/
**名字数 = 结构数**（不等则整图跳过）。宁可少补，不可补错。

---

## 6. 复现

**数据层可以直接复现**（不需要 PDF、不需要 API key）：

```bash
python scripts/make_release_subset.py \
    --master data/sams_full_master.csv \
    --out data/
```

注意 `make_release_subset.py` 读的是 xlsx；CSV 版可先 `pd.read_csv` 或改 `--master` 为
原始 `SAMs_master.xlsx`。

**从文献重新抽取**（需要语料 + LLM API，成本约 4.6 小时 / 3 key 并发）：

```bash
export SAMSX_ROOT=/path/to/workdir           # 中间产物根（默认 tmp/）
export SAMSX_CORPUS=/path/to/paper_data      # MinerU 产物，见 docs/SAMs文献库_接手指南_20261125.md
export SAMSX_LEGACY_MARKDOWN=/path/to/old    # 旧语料（SI 回挂来源）
export SAMSX_DB=/path/to/sams_db             # 抽取结果 / 知识图谱的输出根
export SAMSX_API_KEYS=key1,key2,key3

python -m samsx.cli scan                 # 只建论文清单（不花钱）
python -m samsx.cli extract --resume     # 切块 + 路由 + 抽取（花钱）
python -m samsx.cli build --out _run     # 归并 + 建库（不花钱）

python -m samsx.annotate_devices         # 光照条件标注
python -m samsx.fill_smiles              # ① canonical 名字匹配
python -m samsx.opsin_iupac              # ② OPSIN 解析 IUPAC 名
python -m samsx.ocr_smiles               # ③ 组图 OCR
python -m samsx.merge_by_inchikey        # 按结构归并
python -m samsx.build_master_table       # ★ 生成主表
python -m samsx.build_kg_ready           # 知识图谱原料
python -m samsx.analyze_kg               # 社区/枢纽分析
```

完整顺序与每步耗时：[`scripts/run_pipeline.sh`](scripts/run_pipeline.sh)。

回归测试（0 成本、约 2 分钟、35 条断言）：

```bash
python tests/test_corpus.py
```

> 源码里的默认路径写的是作者开发机的 Windows 路径（`C:/00_lym/...`），
> 换机器时用上面的 `SAMSX_*` 环境变量覆盖即可，不必改代码。
>
> 语料（441 篇 PDF 及其转换产物，约 1.8 GB）**不随仓库分发**——原文版权归各出版方所有。
> 复现抽取需要自行获取 PDF；数据层（本仓库的 CSV）可独立使用。

---

## 7. 已知局限

| 局限 | 数值 | 原因 / 对策 |
|---|---|---|
| 只有 269/606 分子名有结构 | 44 % | 其余是文献代号、聚合物、无结构图的分子 |
| 全量表里 1,206 个分子无器件数据 | — | 文献提及但抽不出配对器件 |
| `arch` 完整率低 | 43.6 % | 器件结构常写在图里，需图像识别 |
| `area` / `pvsk_comp` 缺失 | 67 % / 66 % | 写在实验段落而非表格 |
| 1,612 条器件无分子归属 | — | 保留在未解析池，未进主表 |
| 组件与单电池混在一张表 | 34 条（1.3 %） | 组件 Voc 可 >3 V；单电池统计需按 `voc <= 3` 或 `area <= 1` 过滤 |
| 6 篇综述混入 | 1.4 % | 标题关键词法漏判 |

---

## 8. 引用 / 许可 / 数据

- **代码**（`samsx/`、`scripts/`）：MIT，见 [`LICENSE`](LICENSE)
- **数据**（`data/`）：CC BY 4.0，见 [`LICENSE-DATA`](LICENSE-DATA)
- **原文引文**（`evidence_quote` 列）：版权归各出版方，本仓库以研究引用为目的摘录
  （中位 117 字符），不构成对这些原文的再授权
- 引用信息：[`CITATION.cff`](CITATION.cff)；归档版本见 Zenodo DOI（待发布）

---

## 9. 致谢与来源

语料为 441 篇钙钛矿太阳能电池文献（394 篇进入主表）。
每篇论文的 DOI 都在 `doi` 列中，可据此回溯原文；
`paper_id` 与 `evidence_quote` 联合可定位到具体语句。

工具链依赖：MinerU（PDF→markdown）、RDKit（结构校验）、OPSIN（IUPAC 名→结构）、
MolParser（结构图 OCR）、OpenAI 兼容 LLM 端点（文本抽取）。

# Perovskite SAM Database

从 441 篇钙钛矿太阳能电池文献抽出的 SAM（自组装单分子层）分子—器件性能数据库。
**269 个有结构的分子 · 2,696 条分子—器件记录 · 2,551 个器件 · 359 篇论文**，
每条记录都带原文引文，可回查。

| 目录 | 是什么 | 详情 |
|---|---|---|
| `data/` | 发布数据：主表、分子表、知识图谱、分析报告 | [data/README.md](data/README.md) |
| `samsx/` | 抽取与后处理工具链（Python 包），唯一入口 `python -m samsx.cli` | [samsx/README.md](samsx/README.md) |
| `scripts/` | 发布子集生成 + 完整复现顺序 | [scripts/README.md](scripts/README.md) |
| `tests/` | 回归测试：数据层 28 断言 / 语料层 35 断言 | [tests/README.md](tests/README.md) |
| `docs/` | 方法学、开发复盘、字段字典、Gephi 指南 | [docs/README.md](docs/README.md) |
| `viz/` | 知识图谱可视化产物（静态图 + 交互 HTML） | [viz/README.md](viz/README.md) |
| `examples/` | 5 分钟上手脚本 | [examples/README.md](examples/README.md) |
| `tools/oneoff/` | 一次性分析脚本，不在流水线里 | [tools/oneoff/README.md](tools/oneoff/README.md) |

## 只用数据

```bash
pip install -r requirements.txt
python examples/quickstart.py
```

## 重新生成发布数据（不需要 PDF、不需要 API key）

```bash
python scripts/make_release_subset.py --master data/sams_full_master.csv --out data/
```

## 从文献重新抽取（需要语料 + LLM key，约 4.6 小时）

```bash
cp env.example .samsx.env                  # 按机器改路径
python -m samsx.cli scan                   # 建论文清单（不花钱）
python -m samsx.cli extract --resume --parallel   # 切块 + 路由 + 抽取（花钱）
python -m samsx.cli build --out _run_full  # 归并 + 建库（不花钱）
python -m samsx.cli post                   # 后处理全链（不花钱，~5 分钟）
```

## 方法一句话

LLM 只读文本、只抄原文；所有需要精确的判定——分子量与 InChIKey 重算、
PCE 与 Voc×Jsc×FF 自洽、证据回查、实体归并——全部交给确定性代码。
全文见 [docs/方法学.md](docs/方法学.md)。

## 许可

- 代码（`samsx/`、`scripts/`、`tools/`）：MIT，[LICENSE](LICENSE)
- 数据（`data/`）：CC BY 4.0，[LICENSE-DATA](LICENSE-DATA)
- 引用信息：[CITATION.cff](CITATION.cff)
- `evidence_quote` 列的原文引文版权归各出版方，此处以研究引用为目的摘录

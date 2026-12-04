# tests/ —— 回归测试

两个套件都是普通脚本，不依赖 pytest。

| 脚本 | 断言 | 耗时 | 需要 |
|---|---|---|---|
| `test_release_data.py` | 28 | ~10 秒 | 只要仓库里的 `data/` |
| `test_corpus.py` | 35 | ~2 分钟 | 本机语料（`SAMSX_AI_LAB_DATA` / `SAMSX_LEGACY_MARKDOWN`） |

```bash
python tests/test_release_data.py    # 任何机器都能跑
python tests/test_corpus.py          # 只有装了语料的机器能跑
```

## test_release_data.py 查什么

- 主表与分子表的行数、列数、枚举取值合法
- 跨表一致性：主表 `mol_id` 全部出现在分子表；行数 = 分子表 `n_device_records` 之和
- `release_manifest.json` 的四个数字与数据一致
- 知识图谱节点/边数量，以及 KG 分子节点与主表 `mol_id` 对齐

改动 `scripts/make_release_subset.py` 或 `data/` 之后必须跑这个。

## test_corpus.py 查什么

语料层：论文发现、SI 回挂、章节切分、证据块行号锚定、图注与组图索引、
静默失败防护（不存在的语料根要明确报错而不是返回 0 篇）。

改动 `corpus.py` / `segment.py` / `figindex.py` / `contlist.py` 之后跑这个。

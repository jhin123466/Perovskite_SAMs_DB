# scripts/ —— 发布与复现

| 脚本 | 用途 |
|---|---|
| `make_release_subset.py` | 从全量主表生成 269 发布子集（`sams269_master.csv` / `sams269_molecules.csv` / `release_manifest.json`） |
| `run_pipeline.sh` | 从文献重新抽取的完整顺序，每步标注是否花钱与实测耗时 |

## make_release_subset.py

```bash
python scripts/make_release_subset.py --master data/sams_full_master.csv --out data/
```

`--master` 同时接受 `.csv` 与 `.xlsx`（xlsx 用 `--sheet`，默认 `master`）。
用仓库里的 CSV 重跑，三个产出与现有文件逐字节一致。

## run_pipeline.sh

```bash
bash scripts/run_pipeline.sh
```

等价于：

1. `python tests/test_corpus.py` + `tests/test_release_data.py`（自检，0 成本）
2. `python -m samsx.cli scan`（0 成本）
3. `python -m samsx.cli extract --resume --parallel`（**花钱**，约 4.6 小时 / 3 key）
4. `python -m samsx.cli build --out _run_full`（0 成本，~10 秒）
5. `python -m samsx.cli post`（0 成本，~5 分钟）
6. `python scripts/make_release_subset.py`

只需要数据的话，第 1–5 步全都不用跑。

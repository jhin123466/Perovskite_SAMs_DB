# tools/oneoff/ —— 一次性分析脚本

这里的脚本**不在主流水线里**，不会被 `samsx.cli` 调用，也不会被
`scripts/run_pipeline.sh` 执行。留着是为了可审计：它们记录了某一次具体分析
是怎么做的（判据、坑、实测数字都写在各自 docstring 里），以后要复现同样的
分析可以直接改参数重跑。

删掉也不会影响数据库或知识图谱的生成。

| 脚本 | 当时要回答什么 | 产物 |
|---|---|---|
| `build_sam_table.py` | 「严格 SAM」（必须有锚定基团）那张表怎么筛出来的 | `SAMs_strict.xlsx` |
| `exclude_anomalies.py` | 室内光（iPV）与锡基钙钛矿体系怎么剔除、为什么分开处理 | `SAMs_master_full.xlsx` + `exclusion_log.csv` |
| `render_smiles_gallery.py` | 把所有 SMILES 渲染成分页结构图，人工逐页核对 | `smiles_gallery/*.png` |

## 运行

    python tools/oneoff/build_sam_table.py

路径由 `samsx.config` 提供（仓库根的 `.samsx.env` 或 `SAMSX_*` 环境变量，
见仓库根 `env.example`）。这些脚本是按当时的数据快照写的，
换数据后可能需要改里面的判据常量。

## 已删除的支线

结构图 OCR（MolParser）那条支线已整体移除：`ocr_smiles.py`、
`clean_ocr_smiles.py`、`fix_ocr_pairing.py`、`make_review_pack.py`、
`pdfcrop.py` 都不在仓库里了（git 历史可查）。原因见
`docs/方法学.md` 的「结构从哪来」一节：组图 OCR 的名字↔结构配对在多行排版
下不可靠，宁可少补也不补错。发布数据里的结构由 canonical 库匹配、OPSIN
解析 IUPAC 名，再经人工核对。

#!/usr/bin/env bash
# SAMs 抽取流水线 · 复现顺序
#
# 两条路径，按你的目标选：
#   A. 只用数据 → 不需要跑这里任何东西，见 examples/quickstart.py
#   B. 从文献重新抽取 → 需要语料 (441 篇 MinerU 产物) + LLM API key
#
# 环境：把仓库根的 env.example 复制成 .samsx.env 后按机器改路径，
#       或者直接 export 下面这些变量：
#   SAMSX_ROOT              项目根（语料/参考库/中间产物的基准）
#   SAMSX_AI_LAB_DATA       新语料根（paper_data）
#   SAMSX_LEGACY_MARKDOWN   旧语料根（SI 回挂来源）
#   SAMSX_DB                抽取结果 / 知识图谱 / 分析产物根
#   SAMSX_API_KEYS=key1,key2,key3   多 key 并发；单 key 用 OPENCODE_API_KEY 亦可
#
# 每一步都标注了是否花钱、大致耗时（441 篇、3 key 并发的实测值）。

set -euo pipefail

# ── 0. 自检：不花钱，确认语料接入正常 ─────────────────────────
python tests/test_corpus.py                 # 35 条断言，~2 分钟
python tests/test_release_data.py           # 发布数据层 28 条断言，~10 秒

# ── 1. 建论文清单：不花钱 ────────────────────────────────────
python -m samsx.cli scan                    # 441 篇 → L1_corpus.jsonl

# ── 2. 抽取：花钱，主力耗时 ──────────────────────────────────
#  切块 → 路由（二元判断有没有分子/器件）→ 抽取（抄写 + 强制引文）
#  实测 4.6 小时 / 3 key 并发；--resume 可断点续跑
python -m samsx.cli extract --resume --parallel

# ── 3. 建库：不花钱，~10 秒 ──────────────────────────────────
#  归并五层 → 证据回查 + RDKit 重算 + 区间校验 + PCE 自洽 四道闸门
python -m samsx.cli build --out _run_full

# ── 4. 后处理全链：不花钱，~5 分钟 ───────────────────────────
#  光照标注 → 补 SMILES（canonical 匹配 + OPSIN）→ InChIKey 归并
#  → 主表 → 知识图谱 → 社区分析 → 可视化 → Gephi 导出
python -m samsx.cli post
#
#  等价的单步写法（要跳过某几步就分开跑）：
#    python -m samsx.cli annotate        # 光照条件 + 异常标记，~15 秒
#    python -m samsx.cli fix-light       # 论文级光照补判
#    python -m samsx.cli fill-smiles     # ① 旧 canonical 库名字精确匹配
#    python -m samsx.cli opsin           # ② OPSIN 解析 IUPAC 名（需 JDK + opsin.jar）
#    python -m samsx.cli merge           # 按 InChIKey 归并
#    python -m samsx.cli master          # ★ SAMs_master.xlsx（全量 3,909 行）
#    python -m samsx.cli kg              # 知识图谱节点/边 + graphml
#    python -m samsx.cli analyze         # Louvain 社区 + 枢纽
#    python -m samsx.cli viz             # 静态 PNG+PDF / ECharts / pyvis
#    python -m samsx.cli gephi           # GEXF + 三个 CSV 导入包
#  只要某一种可视化产物：--only static | interactive | pyvis（gephi: gexf | packs）

# ── 5. 发布子集：不花钱，几秒 ────────────────────────────────
python scripts/make_release_subset.py \
    --master "$SAMSX_DB"/01_deliverable/SAMs_master.xlsx \
    --out data/

# 备注
#  · 第 2 步的 LLM 端点必须是 OpenAI 兼容接口（env: SAMSX_BASE_URL / SAMSX_MODEL）
#  · 关掉 reasoning 是唯一有效的提速手段，详见 docs/SAMs数据提取工作流复盘_20261127.md §6.2
#  · 并行 worker >2 时失败率上升（4 并行实测 21 % 失败），建议 ≤2/key
#  · 结构图 OCR（MolParser）支线已移除：名字↔结构配对在多行排版下不可靠，
#    发布数据里的结构由 canonical 匹配 + OPSIN + 人工看图核对得到

#!/usr/bin/env bash
# SAMs 抽取流水线 · 复现顺序
#
# 两条路径，按你的目标选：
#   A. 只用数据 → 不需要跑这里任何东西，见 examples/quickstart.py
#   B. 从文献重新抽取 → 需要语料 (441 篇 MinerU 产物) + LLM API key
#
# 环境：
#   export SAMSX_ROOT=/path/to/workdir          # 产物根，默认找可写的 tmp/
#   export SAMSX_CORPUS=/path/to/paper_data     # MinerU 产物根
#   export SAMSX_LEGACY_MARKDOWN=/path/to/old   # 旧语料（SI 回挂来源）
#   export SAMSX_API_KEYS=key1,key2,key3        # 多 key 并发；单 key 用 OPENCODE_API_KEY 亦可
#
# 每一步都标注了是否花钱、大致耗时（441 篇、3 key 并发的实测值）。

set -euo pipefail

# ── 0. 自检：不花钱，确认语料接入正常 ─────────────────────────
python tests/test_corpus.py                 # 35 条断言，~2 分钟

# ── 1. 建论文清单：不花钱 ────────────────────────────────────
python -m samsx.cli scan                    # 441 篇 → L1_corpus.jsonl

# ── 2. 抽取：花钱，主力耗时 ──────────────────────────────────
#  切块 → 路由（二元判断有没有分子/器件）→ 抽取（抄写 + 强制引文）
#  实测 4.6 小时 / 3 key 并发；--resume 可断点续跑
python -m samsx.cli extract --resume --parallel

# ── 3. 建库：不花钱，~10 秒 ──────────────────────────────────
#  归并五层 → 证据回查 + RDKit 重算 + 区间校验 + PCE 自洽 四道闸门
python -m samsx.cli build --out _run_full

# ── 4. 光照条件标注：不花钱，~15 秒 ──────────────────────────
#  区分 AM1.5 / indoor_led / tandem / unknown，不区分会污染统计
python -m samsx.annotate_devices
python -m samsx.fix_light_by_paper          # 按论文整体修正误标

# ── 5. 结构补全（三级）：① 免费 ② 需 JDK ③ 需 MolParser ─────
python -m samsx.fill_smiles                 # ① 名字精确匹配 canonical 库
python -m samsx.opsin_iupac                 # ② OPSIN 解析 IUPAC 全名（需 Java）
python -m samsx.ocr_smiles                  # ③ 组图 OCR（需 MolParser 权重）

# ── 6. 归并 + 主表：不花钱 ──────────────────────────────────
python -m samsx.merge_by_inchikey           # 1,961 → 1,816 分子（按结构哈希）
python -m samsx.build_master_table          # ★ SAMS_master.xlsx（全量 3,909 行）

# ── 7. 知识图谱与可视化：不花钱 ─────────────────────────────
python -m samsx.build_kg_ready              # 269 分子节点 + 器件/论文/骨架/锚定边
python -m samsx.analyze_kg                  # Louvain 社区（56 个分子家族）+ 枢纽
python -m samsx.make_gephi_pack             # Gephi 导入包
python -m samsx.viz_kg                      # matplotlib 300 DPI 网络图
python -m samsx.viz_kg_interactive          # ECharts 交互式 HTML

# ── 8. 发布子集：不花钱，几秒 ────────────────────────────────
python scripts/make_release_subset.py \
    --master "$SAMSX_ROOT"/01_deliverable/SAMs_master.xlsx \
    --out data/

# 备注
#  · 第 2 步的 LLM 端点必须是 OpenAI 兼容接口（config.py: LLM_BASE_URL / LLM_MODEL）
#  · 关掉 reasoning 是唯一有效的提速手段，详见 docs/ 复盘 §6.2
#  · 并行 worker >2 时失败率上升（4 并行实测 21 % 失败），建议 ≤2/key

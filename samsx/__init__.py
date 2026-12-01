"""samsx · 多尺度 SAM 文献抽取工具链

五层数据库（v2，2026-11-24 重构；v1 的六层已废弃）:
    L1 corpus     论文清单 / 证据块 / 表格行（不可变基础事实）
    L2 molecules  分子（SMILES + RDKit 重算 + 锚定基团判定）
    L3 devices    器件（PCE/Voc/Jsc/FF + 条件），**不含分子归属**
    L4 components 器件 × 分子 多对多，role/ratio 住在这里 ← 复合 SAM 的核心
    L5 aggregates 分子摘要 / 复合体系 / 条件对照（派生，可随时重算）

为什么 role 在 L4 而不在 L2:
    glycine 在「纯 glycine 器件」里是 main_SAM，在「2PACz+glycine Co-SAM
    器件」里是 co_adsorbent。同一个分子，两个角色 —— role 是配对属性。

为什么器件数据只存一份:
    复合器件 (A+B) 的 PCE 在 L3 存一次，L4 里两行都指向同一 device_id。
    下游按分子看时 JOIN 自然 fan-out，不需要复制数据、不会不一致。

用法见 skill `sams-mol-extraction`；入口 `python -m samsx.cli --help`。
"""

__version__ = "0.2.0"
SCHEMA_VERSION = "samsx-2.0"

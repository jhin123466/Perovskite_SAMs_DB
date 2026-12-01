"""L4 成分关联层：器件 × 分子 的多对多关系。

这是整个库的枢纽。旧的 L5 是 1:1 外键（一个器件挂一个分子），
表达不了复合 SAM —— 论文里 "2PACz + glycine Co-SAM" 是一个器件、
两个分子、一条 PCE。

核心设计:
    L3_devices     只知道自己的性能，**不知道**自己含哪些分子
    L4_components  一个器件 N 行，每行一个成分 + 角色 + 配比
    L5_*           从 L2+L3+L4 派生的聚合视图，不存原始事实

为什么 role 必须住在这里而不是分子表:
    glycine 在「纯 glycine 器件」里是 main_SAM，
    在「Co-SAM 器件」里是 co_adsorbent。
    同一个分子，两个角色 —— role 是配对属性，不是分子属性。

数据不重复原则:
    D3 的 PCE 23.46 只在 L3_devices 存一次；L4 里两行都指向同一个 device_id。
    下游要「按分子看器件」时 JOIN 自然 fan-out 成 N 行，不需要复制数据。
"""

from __future__ import annotations

import logging
import re
from dataclasses import dataclass, field

from .reconcile import MergedMolecule, normalize_name

log = logging.getLogger("samsx.components")


# ═══════════════════════════════════════════════════════════
# 角色语义
# ═══════════════════════════════════════════════════════════

# 角色优先级：数值小的更"主"
ROLE_ORDER = {
    "main_SAM": 0,
    "interlayer": 1,
    "passivation": 2,
    "co_adsorbent": 3,
    "additive": 4,
    "unknown": 9,
}

# 参与界面的成分角色（用于判断"这个器件有没有 SAM"）
INTERFACE_ROLES = {"main_SAM", "co_adsorbent", "passivation", "interlayer"}


@dataclass
class ComponentLink:
    """L4 一行：某器件用了某分子，承担某角色。"""

    device_id: str
    paper_id: str
    molecule_key: str | None          # 连到 L2_molecules；未连上为 None
    molecule_name_raw: str            # 原文写法，即使没连上也保留
    role: str = "unknown"
    ratio: str | None = None
    is_primary: bool = False
    link_method: str = "none"
    link_confidence: float = 0.0
    notes: list[str] = field(default_factory=list)

    def to_dict(self) -> dict:
        return dict(self.__dict__, notes=list(self.notes))


@dataclass
class CompositeGroup:
    """L5 派生：由同一组分子构成的复合体系。

    复合体**不是分子** —— 没有分子式、没有 InChIKey，不能进 L2_molecules。
    否则所有 RDKit 字段变 null，还会污染按分子统计的所有指标。
    它在这里作为可查询的分组存在。
    """

    composite_key: str                # 排序后的 molecule_key 拼接
    members: list[str]                # [molecule_key, ...]
    member_names: list[str] = field(default_factory=list)
    n_devices: int = 0
    device_ids: list[str] = field(default_factory=list)
    papers: list[str] = field(default_factory=list)
    pce_best: float | None = None
    pce_median: float | None = None
    roles: dict[str, int] = field(default_factory=dict)   # {role: 出现次数}
    is_composite: bool = True         # False = 单分子（便于统一查询）

    def to_dict(self) -> dict:
        return dict(self.__dict__, members=list(self.members),
                    member_names=list(self.member_names),
                    device_ids=list(self.device_ids),
                    papers=list(self.papers),
                    roles=dict(self.roles))


# ═══════════════════════════════════════════════════════════
# 分子名匹配
# ═══════════════════════════════════════════════════════════

def _expand_aliases(name: str | None) -> set[str]:
    """名字变体，仅用于提示匹配（不用于自动合并）。"""
    if not name:
        return set()
    keys = {normalize_name(name)}
    n = normalize_name(name)

    # 去掉同位/连接位标注
    keys.add(re.sub(r"^(\d+)", "", n))
    # Me-/MeO- 互换（文献里常混用）
    if n.startswith("meo"):
        keys.add("me" + n[3:])
    elif n.startswith("me"):
        keys.add("meo" + n[2:])
    # 去掉尾部数字/字母序号
    keys.add(re.sub(r"[0-9]*$", "", n))
    keys.discard("")
    return keys


class MoleculeMatcher:
    """把成分名匹配到已归并的分子。

    三级：精确名 → 归一化名 → 别名。都失败返回 None，
    但**保留原文名字**（molecule_name_raw），不丢信息。
    """

    def __init__(self, molecules: list[MergedMolecule]):
        self.by_name: dict[str, MergedMolecule] = {}
        self.by_norm: dict[str, MergedMolecule] = {}
        self.by_alias: dict[str, MergedMolecule] = {}
        for m in molecules:
            for n in m.names_all:
                self.by_name.setdefault(n, m)
                self.by_norm.setdefault(normalize_name(n), m)
                for a in _expand_aliases(n):
                    self.by_alias.setdefault(a, m)

    def match(self, raw_name: str | None) -> tuple[MergedMolecule | None, str, float]:
        """返回 (molecule, method, confidence)。"""
        if not raw_name:
            return None, "none", 0.0
        name = str(raw_name).strip()

        if name in self.by_name:
            return self.by_name[name], "exact_name", 1.0
        nn = normalize_name(name)
        if nn in self.by_norm:
            return self.by_norm[nn], "normalized_name", 0.9
        for a in _expand_aliases(name):
            if a in self.by_alias:
                return self.by_alias[a], "alias", 0.75
        return None, "none", 0.0


# ═══════════════════════════════════════════════════════════
# 构建 L4
# ═══════════════════════════════════════════════════════════

def build_component_links(
    devices: list[dict],
    molecules: list[MergedMolecule],
    *,
    paper_molecule_fallback: bool = True,
) -> tuple[list[ComponentLink], list[dict]]:
    """把器件的成分列表展开成 L4 行。

    返回 (links, unresolved)：
      links       已连到分子的成分行
      unresolved  连不上的成分，单独清单供人工看（不丢）

    paper_molecule_fallback: 当成分名匹配不上、但该论文内只有唯一分子时，
    按同篇推断挂上（置信 0.4）。这个策略在单分子论文里很有用，
    在多分子对比论文里会误配，所以置信度标低，且只在唯一时启用。
    """
    matcher = MoleculeMatcher(molecules)

    # 每篇论文的分子集合，用于兜底
    by_paper: dict[str, list[MergedMolecule]] = {}
    for m in molecules:
        for doc in m.dois:
            by_paper.setdefault(str(doc), []).append(m)

    links: list[ComponentLink] = []
    unresolved: list[dict] = []

    for i, d in enumerate(devices):
        paper_id = d.get("paper_id") or ""
        doi = d.get("doi") or ""
        device_id = make_device_id(paper_id, d.get("chunk_id"), i)

        comps = d.get("components") or []
        if not comps:
            # 没解析出成分：不伪造，记进未解析清单
            unresolved.append({
                "device_id": device_id,
                "paper_id": paper_id,
                "molecule_name_raw": None,
                "reason": "no_components",
                "condition_label": d.get("condition_label"),
                "pce": d.get("pce"),
            })
            continue

        for c in comps:
            raw = c.get("name")
            role = c.get("role") or "unknown"

            if role not in ROLE_ORDER:
                role = "unknown"

            mol, method, conf = matcher.match(raw)
            notes: list[str] = []

            if mol is None and paper_molecule_fallback:
                cands = {m.molecule_key: m for m in
                         (by_paper.get(paper_id) or by_paper.get(doi) or [])}
                if len(cands) == 1:
                    mol = next(iter(cands.values()))
                    method, conf = "fuzzy_unique_in_paper", 0.4
                    hints = re.sub(r"[^a-z]", "", normalize_name(raw))
                    notes.append("唯一候选按同篇推断")
                    # 名字差异大时再加提示
                    if hints and hints not in normalize_name(mol.name_primary):
                        notes.append(f"名字差异: {raw!r} vs {mol.name_primary!r}")
                elif len(cands) > 1:
                    notes.append(f"同篇 {len(cands)} 个候选，无法消歧")

            if mol is None:
                unresolved.append({
                    "device_id": device_id,
                    "paper_id": paper_id,
                    "molecule_name_raw": raw,
                    "role": role,
                    "reason": "no_match",
                    "condition_label": d.get("condition_label"),
                    "pce": d.get("pce"),
                })
                notes.append("未链接到分子")

            links.append(
                ComponentLink(
                    device_id=device_id,
                    paper_id=paper_id,
                    molecule_key=mol.molecule_key if mol else None,
                    molecule_name_raw=str(raw) if raw else "",
                    role=role,
                    ratio=c.get("ratio"),
                    is_primary=bool(c.get("is_primary")),
                    link_method=method,
                    link_confidence=conf,
                    notes=notes,
                )
            )

    return links, unresolved


def make_device_id(paper_id: str, chunk_id: str | None, index: int) -> str:
    """器件稳定 ID。用 paper + chunk + 序号，重跑时同一器件 ID 不变。

    ⚠️ 调用约定（曾经踩坑）：`index` 必须是**同一个列表**里的下标。
    2026-11-25 全量后发现 L3 与 L4/L5 的 device_id 交集为 0，根因是：
      - build_device_records 内部先 dedupe_devices，用去重后的 4887 条 enumerate
      - build_component_links / build_composites 用原始的 7494 条 enumerate
    两个下标基准不同，同一器件得到不同 ID。
    修法：三处都基于**同一次去重后的列表**（见 cli.cmd_build）。
    """
    return f"{paper_id}:{chunk_id or 'na'}:{index:05d}"


# ═══════════════════════════════════════════════════════════
# L5 派生聚合
# ═══════════════════════════════════════════════════════════

def build_composites(
    devices: list[dict], links: list[ComponentLink]
) -> list[CompositeGroup]:
    """按「器件含哪些分子」聚合，产复合体系分组。

    单分子器件也会生成一个 is_composite=False 的组，
    这样查询接口统一，不用分两套逻辑。
    """
    dev_by_id = {make_device_id(d.get("paper_id") or "", d.get("chunk_id"), i): d
                 for i, d in enumerate(devices)}

    # device_id → 成分列表
    by_device: dict[str, list[ComponentLink]] = {}
    for l in links:
        by_device.setdefault(l.device_id, []).append(l)

    buckets: dict[str, list[str]] = {}
    members_map: dict[str, list[str]] = {}
    roles_map: dict[str, dict[str, int]] = {}

    for dev_id, comps in by_device.items():
        keys = sorted({c.molecule_key for c in comps if c.molecule_key})
        if not keys:
            continue
        ckey = "+".join(keys)
        buckets.setdefault(ckey, []).append(dev_id)
        members_map[ckey] = keys
        rm = roles_map.setdefault(ckey, {})
        for c in comps:
            if c.molecule_key:
                rm[c.role] = rm.get(c.role, 0) + 1

    out: list[CompositeGroup] = []
    for ckey, dev_ids in buckets.items():
        keys = members_map[ckey]
        g = CompositeGroup(
            composite_key=ckey,
            members=keys,
            n_devices=len(dev_ids),
            device_ids=sorted(dev_ids),
            roles=roles_map.get(ckey, {}),
            is_composite=len(keys) > 1,
        )
        pces = []
        papers = set()
        for dev_id in dev_ids:
            d = dev_by_id.get(dev_id) or {}
            papers.add(d.get("paper_id") or "")
            p = d.get("pce")
            if isinstance(p, (int, float)) and p > 0:
                pces.append(float(p))
        g.papers = sorted(x for x in papers if x)
        if pces:
            import statistics

            g.pce_best = round(max(pces), 3)
            g.pce_median = round(statistics.median(pces), 3)
        out.append(g)

    out.sort(key=lambda g: (-g.n_devices, g.composite_key))
    return out


def attach_member_names(groups: list[CompositeGroup],
                        molecules: list[MergedMolecule]) -> None:
    """给复合组填人可读的分子名。"""
    name_of = {m.molecule_key: m.name_primary for m in molecules}
    for g in groups:
        g.member_names = [name_of.get(k, k) for k in g.members]


@dataclass
class MoleculeDeviceSummary:
    """L5 派生：一个分子（在它参与的所有器件里）的性能概览。

    注意 n_devices 包含它作为 co_adsorbent 参与的器件 ——
    这正是「添加剂也要有器件数据」的需求落点。
    """

    molecule_key: str
    molecule_name: str
    n_devices: int = 0
    n_papers: int = 0
    n_as_main: int = 0
    n_as_co_adsorbent: int = 0
    n_as_additive: int = 0
    n_as_other: int = 0
    n_composite_devices: int = 0      # 参与的器件中属于复合体系的数量
    pce_best: float | None = None
    pce_median: float | None = None
    pce_spread: float | None = None
    device_ids: list[str] = field(default_factory=list)
    papers: list[str] = field(default_factory=list)

    def to_dict(self) -> dict:
        return dict(self.__dict__, device_ids=list(self.device_ids),
                    papers=list(self.papers))


def build_molecule_summaries(
    devices: list[dict],
    links: list[ComponentLink],
    molecules: list[MergedMolecule],
) -> list[MoleculeDeviceSummary]:
    """每个分子 → 它参与的全部器件（含作为共吸附剂参与的）。

    这是回答「2PACz 一共有多少器件」的地方：
    既包括纯 2PACz 器件，也包括 2PACz+glycine 复合器件。
    """
    dev_by_id = {make_device_id(d.get("paper_id") or "", d.get("chunk_id"), i): d
                 for i, d in enumerate(devices)}

    by_mol: dict[str, list[ComponentLink]] = {}
    for l in links:
        if l.molecule_key:
            by_mol.setdefault(l.molecule_key, []).append(l)

    # 复合器件集合（含 ≥2 分子的器件）
    dev_mol_count: dict[str, set[str]] = {}
    for l in links:
        if l.molecule_key:
            dev_mol_count.setdefault(l.device_id, set()).add(l.molecule_key)
    composite_devs = {k for k, v in dev_mol_count.items() if len(v) > 1}

    name_of = {m.molecule_key: m.name_primary for m in molecules}

    out: list[MoleculeDeviceSummary] = []
    for mkey, ls in by_mol.items():
        s = MoleculeDeviceSummary(
            molecule_key=mkey,
            molecule_name=name_of.get(mkey, mkey),
        )
        dev_ids = sorted({l.device_id for l in ls})
        s.device_ids = dev_ids
        s.n_devices = len(dev_ids)

        papers = set()
        pces = []
        for dev_id in dev_ids:
            d = dev_by_id.get(dev_id) or {}
            papers.add(d.get("paper_id") or "")
            p = d.get("pce")
            if isinstance(p, (int, float)) and p > 0:
                pces.append(float(p))
            if dev_id in composite_devs:
                s.n_composite_devices += 1
        s.papers = sorted(x for x in papers if x)
        s.n_papers = len(s.papers)

        for l in ls:
            if l.role == "main_SAM":
                s.n_as_main += 1
            elif l.role == "co_adsorbent":
                s.n_as_co_adsorbent += 1
            elif l.role == "additive":
                s.n_as_additive += 1
            else:
                s.n_as_other += 1

        if pces:
            import statistics

            s.pce_best = round(max(pces), 3)
            s.pce_median = round(statistics.median(pces), 3)
            s.pce_spread = round(max(pces) - min(pces), 3) if len(pces) > 1 else 0.0
        out.append(s)

    out.sort(key=lambda x: (-x.n_devices, x.molecule_name.lower()))
    return out


def link_quality(links: list[ComponentLink], unresolved: list[dict]) -> dict:
    """L4 的连接质量：多少成分挂上了分子、多少是兜底猜的。"""
    total = len(links)
    linked = sum(1 for l in links if l.molecule_key)
    by_method: dict[str, int] = {}
    for l in links:
        by_method[l.link_method] = by_method.get(l.link_method, 0) + 1

    roles: dict[str, int] = {}
    for l in links:
        roles[l.role] = roles.get(l.role, 0) + 1

    return {
        "n_components": total,
        "n_linked": linked,
        "link_rate": round(linked / total, 3) if total else 0.0,
        "n_unresolved": len(unresolved),
        "by_method": by_method,
        "by_role": roles,
        "n_fuzzy": by_method.get("fuzzy_unique_in_paper", 0),
    }

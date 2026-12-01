"""L3 分子归并：跨篇去重、别名合并、冲突裁决。

同一分子在不同论文里有 5 种写法是常态（"Me-4PACz"/"MeO-4PACz"/"4PACz(Me)"）。
这里分三级归并，从强到弱：

    level 1  InChIKey 完全相同          → 一定是同一结构，合并
    level 2  InChIKey 骨架相同(14 字符)  → 同骨架异构体/取代差异，合并但留 conflict 标记
    level 3  别名归一化后同名字符串      → 可能是同一分子，人工复核

**不按名字相似度自动合并** —— "2PACz" 和 "3PACz" 差一个字符却是不同分子，
"Ph-2PACz" 在 PubChem/ChemScene/麦克林三方都被记成 2PADCB。名字相似度
在这个领域是反指标，只用它做候选提示，不做合并依据。
"""

from __future__ import annotations

import logging
import re
from dataclasses import dataclass, field

from . import config
from .validate import guess_backbone_from_name

log = logging.getLogger("samsx.reconcile")


# ═══════════════════════════════════════════════════════════
# 名字归一化
# ═══════════════════════════════════════════════════════════

_PUNCT = re.compile(r"[\s\-_·.,;:()（）\[\]{}'\"]+")
_SUBSCRIPTS = str.maketrans("₀₁₂₃₄₅₆₇₈₉", "0123456789")


def normalize_name(name: str | None) -> str:
    """把分子名压成可比对的形式（不是显示形式）。"""
    if not name:
        return ""
    s = str(name).translate(_SUBSCRIPTS)
    s = s.lower()
    s = s.replace("−", "-")
    # 常见等价写法
    s = s.replace("phosphonicacid", "po3h2").replace("po3h2", "po3h2")
    s = s.replace("carboxylicacid", "cooh")
    s = _PUNCT.sub("", s)
    return s


def expand_aliases(name: str | None) -> set[str]:
    """生成候选别名键，用于宽松匹配（只用于提示，不用于自动合并）。"""
    if not name:
        return set()
    keys = {normalize_name(name)}
    n = normalize_name(name)
    # 去掉常见的同位/连接位标注
    for pat in (r"^(\d+)", r"([a-z])$"):
        keys.add(re.sub(pat, "", n))
    # Me-/MeO- 前缀变体
    if n.startswith("meo"):
        keys.add("me" + n[3:])
    if n.startswith("me") and not n.startswith("meo"):
        keys.add("meo" + n[2:])
    keys.discard("")
    return keys


# ═══════════════════════════════════════════════════════════
# 归并
# ═══════════════════════════════════════════════════════════

@dataclass
class MergedMolecule:
    molecule_key: str                     # 稳定主键（InChIKey 优先，否则 norm name）
    name_primary: str = ""                # 出现次数最多的名字
    names_all: list[str] = field(default_factory=list)
    smiles_canonical: str | None = None
    inchi_key: str | None = None
    ik_skeleton: str | None = None
    structure: dict = field(default_factory=dict)   # StructureFacts.to_dict()
    backbone: str = "unknown"
    anchor: str = "unknown"
    roles: dict[str, int] = field(default_factory=dict)
    dois: list[str] = field(default_factory=list)
    n_mentions: int = 0
    n_papers: int = 0
    status: str = "single"                # single | merged_identical | merged_skeleton | alias_only
    conflicts: list[str] = field(default_factory=list)
    smiles_disagreement: bool = False
    best_confidence: str = "low"
    evidence_sample: list[dict] = field(default_factory=list)

    def to_dict(self) -> dict:
        return dict(
            self.__dict__,
            names_all=list(self.names_all),
            dois=list(self.dois),
            roles=dict(self.roles),
            conflicts=list(self.conflicts),
            evidence_sample=list(self.evidence_sample),
        )


_CONF_RANK = {"high": 3, "medium": 2, "low": 1}


def reconcile_molecules(records: list[dict], paper_meta: dict[str, dict] | None = None) -> list[MergedMolecule]:
    """把逐篇逐块的分子记录归并成唯一分子表。

    records 每项需含: molecule_name, smiles_canonical(可选), inchi_key, ik_skeleton,
    role, paper_id, evidence_*, confidence, structure(可选)
    """
    paper_meta = paper_meta or {}

    # ── 第一遍：按可用主键分组 ──
    by_ik: dict[str, list[dict]] = {}
    by_skel: dict[str, list[dict]] = {}
    by_name: dict[str, list[dict]] = {}

    for r in records:
        ik = r.get("inchi_key")
        skel = r.get("ik_skeleton")
        nn = normalize_name(r.get("molecule_name"))
        if ik:
            by_ik.setdefault(ik, []).append(r)
        if skel:
            by_skel.setdefault(skel, []).append(r)
        if nn:
            by_name.setdefault(nn, []).append(r)

    groups: list[list[dict]] = []
    consumed: set[int] = set()

    def take(rec: dict) -> int:
        return id(rec)

    # level 1：InChIKey 相同直接成组（最强证据）
    for ik, recs in by_ik.items():
        if len(recs) >= 1:
            groups.append(recs)
            for r in recs:
                consumed.add(take(r))

    # level 2：剩下没 InChIKey 的，按骨架归（同骨架不同取代 → 合并但记冲突）
    for skel, recs in by_skel.items():
        rest = [r for r in recs if take(r) not in consumed]
        if len(rest) >= 2:
            # 同骨架但 InChIKey 不同 = 确实是不同分子，不能并
            distinct_ik = {r["inchi_key"] for r in rest if r.get("inchi_key")}
            if len(distinct_ik) <= 1:
                groups.append(rest)
                for r in rest:
                    consumed.add(take(r))

    # level 3：没有 SMILES 的，按归一化名字归（只能算别名候选）
    for nn, recs in by_name.items():
        rest = [r for r in recs if take(r) not in consumed]
        if len(rest) >= 1:
            groups.append(rest)
            for r in rest:
                consumed.add(take(r))

    # ── 第二遍：每组构造 MergedMolecule ──
    merged: list[MergedMolecule] = []
    for grp in groups:
        merged.append(_build_merged(grp, paper_meta))

    # ── 第三遍：同 InChIKey 跨组再合一次（名字归一化把同一分子分到不同组的情况）──
    final: dict[str, MergedMolecule] = {}
    for m in merged:
        key = m.inchi_key or m.ik_skeleton or normalize_name(m.name_primary)
        if key in final:
            final[key] = _merge_two(final[key], m)
        else:
            final[key] = m

    out = sorted(final.values(), key=lambda m: (-m.n_papers, -m.n_mentions, m.name_primary.lower()))
    return out


def _build_merged(grp: list[dict], paper_meta: dict[str, dict]) -> MergedMolecule:
    # 主名：出现次数最多者
    name_counts: dict[str, int] = {}
    for r in grp:
        n = (r.get("molecule_name") or "").strip()
        if n:
            name_counts[n] = name_counts.get(n, 0) + 1
    name_primary = max(name_counts, key=name_counts.get) if name_counts else ""

    # SMILES：取支持度最高者（同 SMILES 出现次数最多），并列取高置信
    smiles_votes: dict[str, int] = {}
    for r in grp:
        s = r.get("smiles_canonical")
        if s:
            smiles_votes[s] = smiles_votes.get(s, 0) + _CONF_RANK.get(r.get("confidence"), 1)
    if smiles_votes:
        smiles_canonical = max(smiles_votes, key=smiles_votes.get)
        smiles_disagreement = len(smiles_votes) > 1
    else:
        smiles_canonical = None
        smiles_disagreement = False

    # 结构事实：从选中的 SMILES 反推
    structure = next(
        (r.get("structure", {}) for r in grp if r.get("smiles_canonical") == smiles_canonical and r.get("structure")),
        {},
    )

    inchi_key = structure.get("inchi_key") or next((r.get("inchi_key") for r in grp if r.get("inchi_key")), None)
    ik_skel = structure.get("ik_skeleton") or next((r.get("ik_skeleton") for r in grp if r.get("ik_skeleton")), None)

    roles: dict[str, int] = {}
    for r in grp:
        role = r.get("role") or "unknown"
        roles[role] = roles.get(role, 0) + 1

    dois = sorted({r.get("doi") or r.get("paper_id") for r in grp if r.get("doi") or r.get("paper_id")})
    papers = {r.get("paper_id") for r in grp if r.get("paper_id")}

    confs = sorted((r.get("confidence") or "low" for r in grp), key=lambda c: -_CONF_RANK.get(c, 0))
    best_conf = confs[0] if confs else "low"

    conflicts: list[str] = []
    if smiles_disagreement:
        conflicts.append(f"smiles_disagreement({len(smiles_votes)} variants)")
        for s, _ in sorted(smiles_votes.items(), key=lambda kv: -kv[1])[:3]:
            conflicts.append(f"  variant: {s[:80]}")

    anchor = structure.get("anchor_primary") or "unknown"
    if anchor in {"unknown", "none"}:
        # 退化：从锚定基团文本猜
        anchor_texts = [r.get("anchoring_group_text") for r in grp if r.get("anchoring_group_text")]
        anchor = _anchor_from_text(anchor_texts[0]) if anchor_texts else "unknown"

    backbone = structure.get("backbone_primary") or "unknown"
    if backbone == "unknown":
        backbone = guess_backbone_from_name(name_primary)

    status = "single"
    if len(papers) > 1:
        status = "merged_identical" if not smiles_disagreement else "merged_skeleton"
    elif not smiles_canonical:
        status = "alias_only"

    evidence_sample = [
        {
            "paper_id": r.get("paper_id"),
            "doi": r.get("doi"),
            "chunk_id": r.get("chunk_id"),
            "source": r.get("source"),
            "line_start": r.get("evidence_line_start"),
            "line_end": r.get("evidence_line_end"),
            "quote": (r.get("evidence_quote") or "")[:300],
            "quote_verified": r.get("quote_verified"),
        }
        for r in grp[:5]
    ]

    key = inchi_key or ik_skel or normalize_name(name_primary) or "unknown"

    return MergedMolecule(
        molecule_key=key,
        name_primary=name_primary,
        names_all=sorted(name_counts, key=lambda n: -name_counts[n]),
        smiles_canonical=smiles_canonical,
        inchi_key=inchi_key,
        ik_skeleton=ik_skel,
        structure=structure,
        backbone=backbone,
        anchor=anchor,
        roles=roles,
        dois=dois,
        n_mentions=len(grp),
        n_papers=len(papers),
        status=status,
        conflicts=conflicts,
        smiles_disagreement=smiles_disagreement,
        best_confidence=best_conf,
        evidence_sample=evidence_sample,
    )


def _merge_two(a: MergedMolecule, b: MergedMolecule) -> MergedMolecule:
    a.names_all = sorted(set(a.names_all) | set(b.names_all))
    a.roles = {k: a.roles.get(k, 0) + b.roles.get(k, 0) for k in set(a.roles) | set(b.roles)}
    a.dois = sorted(set(a.dois) | set(b.dois))
    a.n_mentions += b.n_mentions
    a.n_papers = max(a.n_papers, b.n_papers)
    a.conflicts = a.conflicts + [c for c in b.conflicts if c not in a.conflicts]
    a.smiles_disagreement = a.smiles_disagreement or b.smiles_disagreement
    a.evidence_sample = (a.evidence_sample + b.evidence_sample)[:5]
    if not a.smiles_canonical and b.smiles_canonical:
        a.smiles_canonical = b.smiles_canonical
        a.structure = b.structure
        a.inchi_key = b.inchi_key
        a.ik_skeleton = b.ik_skeleton
    if _CONF_RANK.get(a.best_confidence, 0) < _CONF_RANK.get(b.best_confidence, 0):
        a.best_confidence = b.best_confidence
    return a


_ANCHOR_TEXT_MAP = {
    "po3h2": "phosphonic_acid",
    "phosphonic": "phosphonic_acid",
    "phosphonate": "phosphonic_acid",
    "cooh": "carboxylic_acid",
    "carboxyl": "carboxylic_acid",
    "so3h": "sulfonic_acid",
    "sulfonic": "sulfonic_acid",
    "silane": "silane",
    "si(or)3": "silane",
    "sh": "thiol",
    "thiol": "thiol",
    "catechol": "catechol",
    "boronic": "boronic_acid",
    "hydroxamic": "hydroxamic_acid",
}


def _anchor_from_text(text: str) -> str:
    if not text:
        return "unknown"
    low = normalize_name(text)
    for k, v in _ANCHOR_TEXT_MAP.items():
        if k in low:
            return v
    return "unknown"


# ═══════════════════════════════════════════════════════════
# L5 界面堆叠：把分子接到器件上
# ═══════════════════════════════════════════════════════════

@dataclass
class StackLink:
    device_key: str
    molecule_key: str | None
    molecule_name_raw: str | None
    link_method: str          # exact_name | normalized_name | alias | fuzzy
    link_confidence: float
    paper_id: str
    notes: list[str] = field(default_factory=list)

    def to_dict(self) -> dict:
        return dict(self.__dict__, notes=list(self.notes))


def build_stack_links(
    devices: list[dict], molecules: list[MergedMolecule]
) -> list[StackLink]:
    """把每条器件记录接到分子上。

    连接策略（按可靠性降序）：
      1. 原始名字精确命中某分子的 names_all
      2. 归一化名命中
      3. 别名键命中
      4. 同篇论文内若是唯一分子，强制挂上并标 fuzzy
      5. 都失败 → molecule_key=None，但保留 molecule_name_raw（不丢信息，标未链接）
    """
    name_index: dict[str, MergedMolecule] = {}
    norm_index: dict[str, MergedMolecule] = {}
    alias_index: dict[str, MergedMolecule] = {}
    for m in molecules:
        for n in m.names_all:
            name_index.setdefault(n, m)
            norm_index.setdefault(normalize_name(n), m)
            for a in expand_aliases(n):
                alias_index.setdefault(a, m)

    # 每篇论文内的分子集合（用于策略 4）
    by_paper: dict[str, list[MergedMolecule]] = {}
    for m in molecules:
        for doc in m.dois:
            by_paper.setdefault(doc, []).append(m)

    links: list[StackLink] = []
    for i, d in enumerate(devices):
        raw = d.get("molecule_name")
        paper_id = d.get("paper_id") or ""
        doi = d.get("doi") or ""
        dev_key = f"{paper_id}:{d.get('chunk_id')}:{i:04d}"
        notes: list[str] = []
        target = None
        method = "none"
        conf = 0.0

        if raw:
            if raw in name_index:
                target, method, conf = name_index[raw], "exact_name", 1.0
            elif normalize_name(raw) in norm_index:
                target, method, conf = norm_index[normalize_name(raw)], "normalized_name", 0.9
            else:
                for a in expand_aliases(raw):
                    if a in alias_index:
                        target, method, conf = alias_index[a], "alias", 0.75
                        break

        if target is None:
            cands = by_paper.get(paper_id) or by_paper.get(doi) or []
            uniq = {c.molecule_key: c for c in cands}
            if len(uniq) == 1:
                target, method, conf = next(iter(uniq.values())), "fuzzy_unique_in_paper", 0.4
                notes.append("唯一候选，按同篇推断")
            elif len(uniq) > 1:
                notes.append(f"同篇 {len(uniq)} 个候选，无法消歧")
        if target is None:
            notes.append("未链接到分子")

        links.append(
            StackLink(
                device_key=dev_key,
                molecule_key=target.molecule_key if target else None,
                molecule_name_raw=raw,
                link_method=method,
                link_confidence=conf,
                paper_id=paper_id,
                notes=notes,
            )
        )
    return links

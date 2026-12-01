"""L3 校验：RDKit 确定性重算 + 证据锚回查 + 物理量区间检查。

这一层是整个方案的地基。抽取交给 LLM，**判定交给代码**：
- 分子量/分子式/InChIKey/环数/锚定基团 —— RDKit 算，不问 LLM
- 证据锚是否存在 —— 字符串回查，不问 LLM
- PCE 与 Voc×Jsc×FF 是否自洽 —— 算术，不问 LLM

为什么必须这样：canonical 库里 1PATAT-C3 的 SMILES 张冠李戴、
3Ph-4PACz 是磷酸二酯中间体，两条都通过了当时的人工审核，
说明"看起来对"不是判据。只有可复算的量才是判据。
"""

from __future__ import annotations

import logging
import re
import unicodedata
from dataclasses import dataclass, field
from difflib import SequenceMatcher

from . import config

log = logging.getLogger("samsx.validate")

try:
    from rdkit import Chem, RDLogger

    RDLogger.DisableLog("rdApp.*")
    from rdkit.Chem import Descriptors, rdMolDescriptors

    RDKIT_OK = True
except Exception:  # noqa: BLE001
    RDKIT_OK = False
    log.warning("RDKit 不可用，结构字段将全部留空")


# ═══════════════════════════════════════════════════════════
# 证据锚回查
# ═══════════════════════════════════════════════════════════

_WS = re.compile(r"\s+")


def _norm(s: str) -> str:
    """归一化：去连字符断行、压空白、统一破折号/引号、小写。

    PDF→markdown 会在行尾插软连字符，且化学名里常见 U+2010 等异体连字符，
    不归一化会导致合法引用被判为"找不到"。
    """
    if not s:
        return ""
    s = unicodedata.normalize("NFKC", s)
    for ch in ("\u2010", "\u2011", "\u2012", "\u2013", "\u2014", "\u2212"):
        s = s.replace(ch, "-")
    s = s.replace("\u00ad", "")          # soft hyphen
    s = s.replace("\u2019", "'").replace("\u2018", "'")
    s = s.replace("\u201c", '"').replace("\u201d", '"')
    s = s.replace("-\n", "")             # 行尾断词
    s = _WS.sub(" ", s)
    return s.strip().lower()


def verify_quote(quote: str, source_text: str) -> tuple[bool, float]:
    """检查 quote 是否真的出自源文本。

    返回 (ok, ratio)。ratio 是归一化后的最大相似度，用于分级：
    >= QUOTE_MATCH_MIN_RATIO 视为通过；低于则标记 suspect。
    """
    if not quote or not source_text:
        return False, 0.0

    nq = _norm(quote)
    ns = _norm(source_text)
    if not nq:
        return False, 0.0

    # 1) 精确子串
    if nq in ns:
        return True, 1.0

    # 2) 允许中间被省略号/省略词截断：取 quote 的前后半段分别查
    if len(nq) > 60:
        head, tail = nq[:40], nq[-40:]
        if head in ns and tail in ns:
            return True, 0.95

    # 3) 模糊：在源文本里滑窗找最相似片段
    ratio = 0.0
    window = len(nq)
    if len(ns) > window:
        sm = SequenceMatcher(None, autojunk=False)
        # 用首个词做锚点定位，避免 O(n^2) 全滑窗
        first = nq.split(" ")[0][:12]
        start = 0
        while True:
            idx = ns.find(first, start)
            if idx == -1:
                break
            seg = ns[max(0, idx - 20) : idx + window + 20]
            sm.set_seq1(nq)
            sm.set_seq2(seg)
            ratio = max(ratio, sm.ratio())
            start = idx + 1
            if ratio >= config.QUOTE_MATCH_MIN_RATIO:
                break
    else:
        ratio = SequenceMatcher(None, nq, ns, autojunk=False).ratio()

    return ratio >= config.QUOTE_MATCH_MIN_RATIO, round(ratio, 3)


# ═══════════════════════════════════════════════════════════
# RDKit 结构重算
# ═══════════════════════════════════════════════════════════

_ANCHOR_PATTS: dict[str, object] = {}
if RDKIT_OK:
    for _name, _smarts in config.ANCHOR_SMARTS.items():
        try:
            _p = Chem.MolFromSmarts(_smarts)
            if _p is not None:
                _ANCHOR_PATTS[_name] = _p
        except Exception:  # noqa: BLE001
            pass


def canonicalize_smiles(smiles: str | None) -> tuple[str | None, str | None]:
    """返回 (canonical_smiles, error)。不合法时 canonical 为 None。"""
    if not smiles or not RDKIT_OK:
        return None, "no_smiles" if not smiles else "no_rdkit"
    s = str(smiles).strip().strip('"').strip("'")
    if not s:
        return None, "empty"
    try:
        mol = Chem.MolFromSmiles(s)
        if mol is None:
            return None, "unparsable"
        return Chem.MolToSmiles(mol), None
    except Exception as exc:  # noqa: BLE001
        return None, f"error:{exc}"


@dataclass
class StructureFacts:
    """RDKit 能算出来的全部字段（对应 canonical 库的"RDKit 重算层"）。"""

    smiles_canonical: str | None = None
    inchi_key: str | None = None
    ik_skeleton: str | None = None
    formula: str | None = None
    molwt_avg: float | None = None
    molwt_exact: float | None = None
    heavy_atoms: int | None = None
    rings: int | None = None
    aromatic_rings: int | None = None
    aliphatic_rings: int | None = None
    hbd: int | None = None
    hba: int | None = None
    rotatable_bonds: int | None = None
    tpsa: float | None = None
    logp: float | None = None
    fraction_csp3: float | None = None
    formal_charge: int | None = None
    anchor_primary: str = "unknown"
    anchors_all: list[str] = field(default_factory=list)
    n_anchor_sites: int = 0
    backbone_primary: str = "unknown"
    parse_error: str | None = None

    def to_dict(self) -> dict:
        return dict(self.__dict__, anchors_all=list(self.anchors_all))


def compute_structure(smiles: str | None) -> StructureFacts:
    """从 SMILES 重算全部结构字段。失败时返回带 parse_error 的空壳。"""
    facts = StructureFacts()
    canon, err = canonicalize_smiles(smiles)
    if canon is None:
        facts.parse_error = err
        return facts
    facts.smiles_canonical = canon

    mol = Chem.MolFromSmiles(canon)
    if mol is None:
        facts.parse_error = "unparsable_canonical"
        return facts

    try:
        facts.inchi_key = Chem.MolToInchiKey(mol)
        facts.ik_skeleton = facts.inchi_key.split("-")[0] if facts.inchi_key else None
        facts.formula = rdMolDescriptors.CalcMolFormula(mol)
        facts.molwt_avg = round(Descriptors.MolWt(mol), 3)
        facts.molwt_exact = round(Descriptors.ExactMolWt(mol), 4)
        facts.heavy_atoms = mol.GetNumHeavyAtoms()
        facts.rings = rdMolDescriptors.CalcNumRings(mol)
        facts.aromatic_rings = rdMolDescriptors.CalcNumAromaticRings(mol)
        facts.aliphatic_rings = rdMolDescriptors.CalcNumAliphaticRings(mol)
        facts.hbd = rdMolDescriptors.CalcNumHBD(mol)
        facts.hba = rdMolDescriptors.CalcNumHBA(mol)
        facts.rotatable_bonds = rdMolDescriptors.CalcNumRotatableBonds(mol)
        facts.tpsa = round(Descriptors.TPSA(mol), 2)
        facts.logp = round(Descriptors.MolLogP(mol), 3)
        facts.fraction_csp3 = round(rdMolDescriptors.CalcFractionCSP3(mol), 3)
        facts.formal_charge = Chem.GetFormalCharge(mol)
    except Exception as exc:  # noqa: BLE001
        facts.parse_error = f"descriptor:{exc}"
        return facts

    # 锚定基团：命中即计，一个分子可有多个锚点
    hits: list[str] = []
    sites = 0
    for name, patt in _ANCHOR_PATTS.items():
        matches = mol.GetSubstructMatches(patt)
        if matches:
            hits.append(name)
            sites = max(sites, len(matches))
    facts.anchors_all = hits
    facts.n_anchor_sites = sites
    facts.anchor_primary = hits[0] if hits else "none"

    # 骨架：先看 SMARTS 层面能识别的大环系，退化为名字关键词
    facts.backbone_primary = _guess_backbone_from_structure(mol)
    return facts


def _guess_backbone_from_structure(mol) -> str:
    """从二维结构猜骨架。只覆盖本项目高频的几类，其余留 unknown 交名字兜底。"""
    checks = [
        ("carbazole", "c1ccc2c(c1)[nH]c1ccccc12"),
        ("carbazole_n_sub", "[nX3](c1ccccc1)(c1ccccc1)"),
        ("triphenylamine", "c1ccccc1[NX3](c1ccccc1)c1ccccc1"),
        ("phenothiazine", "c1ccc2c(c1)Sc1ccccc1N2"),
        ("phenoxazine", "c1ccc2c(c1)Oc1ccccc1N2"),
        ("fluorene", "c1ccc2c(c1)Cc1ccccc12"),
        ("spirobifluorene", "C1(c2ccccc2-c2ccccc12)c1ccccc1"),
        ("thiophene_chain", "c1ccsc1"),
        ("fullerene", "c1ccc2ccc3cccc4ccc1c234"),
    ]
    for name, smarts in checks:
        try:
            p = Chem.MolFromSmarts(smarts)
            if p is not None and mol.HasSubstructMatch(p):
                return name
        except Exception:  # noqa: BLE001
            continue
    return "unknown"


def guess_backbone_from_name(name: str | None) -> str:
    if not name:
        return "unknown"
    low = name.lower().replace("-", "").replace(" ", "")
    for backbone, keys in config.BACKBONE_KEYWORDS.items():
        for k in keys:
            if k in low:
                return backbone
    return "unknown"


# ═══════════════════════════════════════════════════════════
# 物理量区间与自洽性
# ═══════════════════════════════════════════════════════════

@dataclass
class DeviceChecks:
    flags: list[str] = field(default_factory=list)
    pce_computed: float | None = None
    pce_deviation: float | None = None
    ok: bool = True

    def to_dict(self) -> dict:
        return dict(self.__dict__, flags=list(self.flags))


def check_device(pce, voc, jsc, ff, area) -> DeviceChecks:
    chk = DeviceChecks()
    r = config.RANGES

    def out_of_range(v, lo_hi, tag):
        if v is None:
            return
        lo, hi = lo_hi
        if not (lo <= v <= hi):
            chk.flags.append(f"{tag}_out_of_range({v})")
            chk.ok = False

    out_of_range(pce, r.pce, "pce")
    out_of_range(voc, r.voc, "voc")
    out_of_range(jsc, r.jsc, "jsc")
    out_of_range(ff, r.ff, "ff")
    if area is not None and area <= 0:
        chk.flags.append(f"area_nonpositive({area})")
        chk.ok = False

    # FF 若被写成 0-1 小数，自动换算并留痕
    if ff is not None and 0 < ff <= 1.0:
        chk.flags.append("ff_rescaled_from_fraction")

    # 自洽性：PCE ≈ Voc*Jsc*FF/100
    if None not in (voc, jsc, ff) and voc > 0 and jsc > 0 and ff > 0:
        calc = voc * jsc * ff / 100.0
        chk.pce_computed = round(calc, 3)
        if pce is not None and pce > 0:
            dev = abs(calc - pce) / max(pce, 1e-6)
            chk.pce_deviation = round(dev, 3)
            if dev > config.PCE_SELFCONSISTENCY_TOL:
                chk.flags.append(f"pce_inconsistent(calc={calc:.2f},reported={pce:.2f})")
                chk.ok = False
    return chk


def normalize_device(rec: dict) -> dict:
    """FF 小数→百分数、单位清洗。原地改造前先拷贝。"""
    d = dict(rec)
    ff = d.get("ff")
    if ff is not None and 0 < ff <= 1.0:
        d["ff"] = round(ff * 100.0, 3)
    pce = d.get("pce")
    if pce is not None and 0 < pce <= 1.0:
        # 0.214 这种写法：只有当 ff/voc/jsc 组合能对上时才换算，否则可能真是 0.9%
        voc, jsc, f = d.get("voc"), d.get("jsc"), d.get("ff")
        if None not in (voc, jsc, f) and voc > 0 and jsc > 0 and f > 0:
            calc = voc * jsc * f / 100.0
            if abs(calc - pce * 100.0) < abs(calc - pce):
                d["pce"] = round(pce * 100.0, 3)
                d["_pce_rescaled"] = True
    return d

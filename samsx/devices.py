"""L3 器件层：器件记录本身 + 条件维度归一化 + 条件对照。

这一层**不知道器件含哪些分子** —— 归属关系全在 components.py 的 L4。
这样切分的好处：器件的 PCE 只存一份，不会被复合 SAM 复制成 N 份；
改归并规则时也不用碰器件数据。

条件维度（面积分档/架构/堆叠签名/溶剂/退火）留在这里，因为它们是
器件自身的属性，不是「器件×分子」的属性。
"""

from __future__ import annotations

import logging
import re
import statistics
from dataclasses import dataclass, field

log = logging.getLogger("samsx.devices")


# ═══════════════════════════════════════════════════════════
# 条件维度归一化
# ═══════════════════════════════════════════════════════════

# 面积分档（cm²）。分档而不是留原值：同一论文里 0.09 和 0.095 没实质差别，
# 但 0.09 和 1.0 是不同器件类型
AREA_BINS = [
    (0.0, 0.05, "tiny"),      # < 0.05，微型
    (0.05, 0.2, "small"),     # 0.05–0.2，实验室常规小面积
    (0.2, 1.0, "medium"),     # 0.2–1，较大面积
    (1.0, 10.0, "large"),     # 1–10，组件级
    (10.0, 1e9, "module"),    # >10，模组
]

STACK_PATTERNS = [
    ("nip", re.compile(r"\bn-?i-?p\b|\bnip\b|TiO2|SnO2|C60.*perovskite|perovskite/(C60|PCBM)", re.I)),
    ("pin", re.compile(r"\bp-?i-?n\b|\bpin\b|NiOx?|PTAA|SAM.*perovskite|perovskite/(C60|BCP)", re.I)),
    ("inverted", re.compile(r"invert", re.I)),
    ("regular", re.compile(r"regular|conventional", re.I)),
]

STACK_TOKENS = (
    "ITO", "FTO", "IZO", "AZO",
    "NiOx", "NiO", "PTAA", "PEDOT", "Poly-TPD", "TFB", "PVK",
    "SAM", "2PACz", "Me-4PACz", "4PADCB", "C60", "PCBM", "ICBA",
    "BCP", "SnO2", "TiO2", "LiF", "Ag", "Au", "Cu", "Al", "MoOx", "Spiro",
)


def area_bin(area) -> str:
    if area is None:
        return "unknown"
    try:
        a = float(area)
    except (TypeError, ValueError):
        return "unknown"
    if a <= 0:
        return "unknown"
    for lo, hi, name in AREA_BINS:
        if lo <= a < hi:
            return name
    return "module"


def normalize_stack(stack_text: str | None) -> dict:
    """从器件结构文本解析架构类型 + 层序列。"""
    out = {"arch": "unknown", "layers": [], "has_sam_layer": False,
           "electrodes": [], "transport": []}
    if not stack_text:
        return out

    s = str(stack_text)
    out["layers"] = [x.strip() for x in re.split(r"[/|>→]", s) if x.strip()]

    for name, patt in STACK_PATTERNS:
        if patt.search(s):
            out["arch"] = name
            break

    low = s.lower()
    out["has_sam_layer"] = any(k.lower() in low
                               for k in ("sam", "pacz", "padcb", "pa2d"))
    for tok in STACK_TOKENS:
        if tok.lower() in low:
            if tok in ("ITO", "FTO", "IZO", "AZO", "Ag", "Au", "Cu", "Al"):
                out["electrodes"].append(tok)
            elif tok != "SAM":
                out["transport"].append(tok)
    return out


def stack_signature(stack_text: str | None) -> str:
    """器件结构的稳定签名，用于判断"是不是同一套结构"。

    把具体的 SAM 分子名抹成 SAM —— 比较结构时不该受分子名影响。
    """
    if not stack_text:
        return "unknown"
    norm = normalize_stack(stack_text)
    if norm["layers"]:
        sig = []
        for layer in norm["layers"]:
            l = layer.strip()
            if any(k in l.lower() for k in ("pacz", "padcb", "sam", "pa2d")):
                sig.append("SAM")
            else:
                sig.append(l)
        return "/".join(sig)
    return str(stack_text)[:80]


_COMP_SUB = str.maketrans("₀₁₂₃₄₅₆₇₈₉", "0123456789")


def normalize_comp(comp: str | None) -> str | None:
    """钙钛矿组分归一：去空格、统一下标。不做化学重排（容易出错）。"""
    if not comp:
        return None
    s = str(comp).translate(_COMP_SUB)
    s = re.sub(r"\s+", "", s)
    return s or None


# ═══════════════════════════════════════════════════════════
# L3 数据结构
# ═══════════════════════════════════════════════════════════

@dataclass
class DeviceRecord:
    """一条 L3 器件记录。不含分子归属。"""

    device_id: str
    paper_id: str
    doi: str | None = None
    condition_label: str | None = None

    pce: float | None = None
    voc: float | None = None
    jsc: float | None = None
    ff: float | None = None
    area: float | None = None
    area_bin: str = "unknown"

    stack_text: str | None = None
    stack_sig: str = "unknown"
    arch: str = "unknown"
    pvsk_comp: str | None = None

    annealing_temp_c: float | None = None
    solvent: str | None = None
    concentration_mM: float | None = None
    interface_role: str | None = None

    is_best: bool = False
    is_average: bool = False

    chunk_id: str | None = None
    evidence_line_start: int | None = None
    evidence_line_end: int | None = None
    evidence_quote: str | None = None
    quote_verified: bool = False
    quote_ratio: float | None = None
    confidence: str = "low"
    flags: list[str] = field(default_factory=list)
    device_ok: bool = True

    # 运行时填充：该器件的成分数（>1 即复合），由 L4 回填
    n_components: int = 0
    is_composite: bool = False

    def to_dict(self) -> dict:
        return dict(self.__dict__, flags=list(self.flags))


def _has_full_params(d: dict) -> bool:
    """是否是一条「来自表格」的完整记录（有 Voc+Jsc+FF）。"""
    return all(d.get(k) not in (None, "", "null")
               for k in ("voc", "jsc", "ff"))


def _round2(v):
    try:
        return round(float(v), 2)
    except (TypeError, ValueError):
        return None


def _pick_best(cands: list[dict]) -> dict:
    """同组里挑最可信、字段最全的一条。"""
    def score(d):
        n_filled = sum(1 for k in ("stack_text", "pvsk_comp", "area", "voc",
                                   "jsc", "ff", "condition_label")
                       if d.get(k) not in (None, "", "unknown"))
        return (
            1 if _has_full_params(d) else 0,
            1 if d.get("quote_verified") else 0,
            float(d.get("quote_ratio") or 0),
            n_filled,
        )

    return max(cands, key=score)


def _merge_into(best: dict, others: list[dict]) -> None:
    """把同组其他记录里的独有字段补进 best。"""
    for other in others:
        if other is best:
            continue
        # 先复制 items 再遍历：下面可能会往 best 里加键
        for k, v in list(other.items()):
            if best.get(k) in (None, "", "unknown", []) and \
                    v not in (None, "", "unknown", []):
                best[k] = v
        # 审计标记写在 other 上（不参与下一轮遍历）
        other["_merged_into"] = best.get("chunk_id")


def dedupe_devices(devices: list[dict]) -> tuple[list[dict], list[dict]]:
    """跨来源去重：同一论文里同一器件只留一条。

    ## 实测问题的形态

    单篇 18 条器件只有 11 个唯一 PCE，`22.13` 出现 6 次。逐条看：

        (22.13, None, None, None, 'optimized, MeO-2PACz substrate with excess PbI2')
        (22.13, 1.12, 24.93, 79.08, 'reverse scan')          ← 表格里的完整行
        (22.13, None, None, None, '5 mol% excess PbI2')       ← 叙述性提及
        (22.13, 1.12, 24.83, 79.08, 'champion device, reverse scan')
        (22.13, None, None, None, '5 mol% PbI2 optimized')
        (22.13, None, None, None, '5 mol% PbI2')

    它们是**同一个器件**：正文一句 "achieves PCE of 22.13%" + SI 表格一行。
    叙述性记录的 condition_label 措辞各异（"5 mol% PbI2" vs "optimized"），
    所以按 label 区分会把它们判成不同器件 —— 这是上一版的错。

    ## 正确判据

    按 (paper_id, PCE) 分组，组内分两类：
      - **完整记录**：有 Voc+Jsc+FF（来自表格）
      - **叙述记录**：只有 PCE（来自正文句子）

    合并规则：
      - 有完整记录 → 叙述记录并入最完整的那个（字段互补，不丢信息）
      - 多个完整记录且参数相同 → 合并（正扫/反扫同一器件）
      - 多个完整记录但参数不同 → **保持分开**（可能是真不同器件）
      - 全是叙述记录 → 合并成一条

    ⚠️ 已知局限：两个真实器件恰巧 PCE 相同、且都是叙述性提及会被误合并。
    概率低，且这种情况下本来也区分不出，接受。
    """
    groups: dict[tuple, list[dict]] = {}
    order: list[tuple] = []
    for d in devices:
        pid = d.get("paper_id") or ""
        pce = _round2(d.get("pce"))
        # 没 PCE 的记录无法可靠归组（可能是 Voc/Jsc 单独报告），不合并
        fp = (pid, pce) if pce is not None else (pid, "nopce", id(d))
        if fp not in groups:
            groups[fp] = []
            order.append(fp)
        groups[fp].append(d)

    kept: list[dict] = []
    dropped: list[dict] = []

    for fp in order:
        group = groups[fp]
        if len(group) == 1:
            kept.append(group[0])
            continue

        full = [d for d in group if _has_full_params(d)]
        partial = [d for d in group if not _has_full_params(d)]

        if not full:
            # 全是叙述记录：合并成一条
            best = _pick_best(group)
            others = [d for d in group if d is not best]
            _merge_into(best, others)
            dropped.extend(others)
            kept.append(best)
            continue

        # 有完整记录：先把参数相同的完整记录聚到一起，再吸叙述记录
        sig_groups: dict[tuple, list[dict]] = {}
        for d in full:
            sig = (_round2(d.get("voc")), _round2(d.get("jsc")), _round2(d.get("ff")))
            sig_groups.setdefault(sig, []).append(d)

        for sig, same in sig_groups.items():
            best = _pick_best(same + partial)
            others = [d for d in same + partial if d is not best]
            if others:
                _merge_into(best, others)
                dropped.extend(others)
            kept.append(best)

    return kept, dropped


def build_device_records(devices: list[dict], *, skip_dedupe: bool = False) -> list[DeviceRecord]:
    """把抽取结果归一化成 L3 记录。

    skip_dedupe: 调用方已去重过时传 True，避免重复去重导致 index 基准变化。
    """
    from .components import make_device_id

    if not skip_dedupe:
        devices, _dropped = dedupe_devices(devices)

    out: list[DeviceRecord] = []
    for i, d in enumerate(devices):
        stack = d.get("stack_text")
        norm = normalize_stack(stack)
        pce = d.get("pce")
        out.append(
            DeviceRecord(
                device_id=make_device_id(d.get("paper_id") or "",
                                         d.get("chunk_id"), i),
                paper_id=d.get("paper_id") or "",
                doi=d.get("doi"),
                condition_label=d.get("condition_label"),
                pce=float(pce) if isinstance(pce, (int, float)) else None,
                voc=d.get("voc"),
                jsc=d.get("jsc"),
                ff=d.get("ff"),
                area=d.get("area"),
                area_bin=area_bin(d.get("area")),
                stack_text=stack,
                stack_sig=stack_signature(stack),
                arch=norm["arch"],
                pvsk_comp=normalize_comp(d.get("pvsk_comp")),
                annealing_temp_c=d.get("annealing_temp_c"),
                solvent=d.get("solvent"),
                concentration_mM=d.get("concentration_mM"),
                interface_role=d.get("interface_role"),
                is_best=bool(d.get("is_best")),
                is_average=bool(d.get("is_average")),
                chunk_id=d.get("chunk_id"),
                evidence_line_start=d.get("evidence_line_start"),
                evidence_line_end=d.get("evidence_line_end"),
                evidence_quote=d.get("evidence_quote"),
                quote_verified=bool(d.get("quote_verified")),
                quote_ratio=d.get("quote_ratio"),
                confidence=d.get("confidence") or "low",
                flags=list(d.get("flags") or []),
                device_ok=bool(d.get("device_ok", True)),
                n_components=len(d.get("components") or []),
                is_composite=len(d.get("components") or []) > 1,
            )
        )
    return out


# ═══════════════════════════════════════════════════════════
# 条件对照
# ═══════════════════════════════════════════════════════════

@dataclass
class ContrastPair:
    """同一论文内 PCE 差异显著的两个器件。

    注意：这里的分子归属由调用方从 L4 传入，因为这一层本不知道分子。
    """

    paper_id: str
    device_hi: str
    device_lo: str
    pce_hi: float
    pce_lo: float
    delta: float
    shared_molecules: list[str] = field(default_factory=list)
    differing_dims: list[str] = field(default_factory=list)
    note: str = ""

    def to_dict(self) -> dict:
        return dict(self.__dict__,
                    shared_molecules=list(self.shared_molecules),
                    differing_dims=list(self.differing_dims))


def find_contrasts(
    records: list[DeviceRecord],
    *,
    device_molecules: dict[str, list[str]] | None = None,
    min_delta: float = 2.0,
    max_per_paper: int = 20,
    require_shared_molecule: bool = True,
) -> list[ContrastPair]:
    """找同篇内 PCE 差异大的器件对。

    为什么限定同篇：跨论文会比较实验室/年份/表征水平差异，混进来说不清。
    同篇内比较是「分子/条件变、其余尽量不变」的天然对照。

    require_shared_molecule=True 时，只保留**至少共享一个分子**的对
    —— 这才是「同一分子在不同条件下表现不同」的证据。关掉会得到
    「同篇不同分子」的对比，那是另一类信息。
    """
    device_molecules = device_molecules or {}

    by_paper: dict[str, list[DeviceRecord]] = {}
    for r in records:
        if r.pce is None or r.pce <= 0:
            continue
        by_paper.setdefault(r.paper_id, []).append(r)

    pairs: list[ContrastPair] = []
    for paper, recs in by_paper.items():
        if len(recs) < 2:
            continue
        recs = sorted(recs, key=lambda r: -r.pce)
        made = 0
        for i in range(len(recs)):
            for j in range(i + 1, len(recs)):
                hi, lo = recs[i], recs[j]
                delta = hi.pce - lo.pce
                if delta < min_delta:
                    continue

                m_hi = set(device_molecules.get(hi.device_id) or [])
                m_lo = set(device_molecules.get(lo.device_id) or [])
                shared = sorted(m_hi & m_lo)
                if require_shared_molecule and not shared:
                    continue

                dims = []
                if hi.area_bin != lo.area_bin:
                    dims.append(f"area:{lo.area_bin}→{hi.area_bin}")
                if hi.arch != lo.arch:
                    dims.append(f"arch:{lo.arch}→{hi.arch}")
                if hi.stack_sig != lo.stack_sig:
                    dims.append("stack")
                if hi.pvsk_comp != lo.pvsk_comp:
                    dims.append("pvsk_comp")
                if hi.solvent != lo.solvent:
                    dims.append(f"solvent:{lo.solvent}→{hi.solvent}")
                if (hi.annealing_temp_c != lo.annealing_temp_c
                        and None not in (hi.annealing_temp_c, lo.annealing_temp_c)):
                    dims.append(f"anneal:{lo.annealing_temp_c}→{hi.annealing_temp_c}C")
                if (hi.concentration_mM != lo.concentration_mM
                        and None not in (hi.concentration_mM, lo.concentration_mM)):
                    dims.append(f"conc:{lo.concentration_mM}→{hi.concentration_mM}mM")
                if hi.n_components != lo.n_components:
                    dims.append(f"composite:{lo.n_components}→{hi.n_components}mol")

                pairs.append(
                    ContrastPair(
                        paper_id=paper,
                        device_hi=hi.device_id,
                        device_lo=lo.device_id,
                        pce_hi=round(hi.pce, 2),
                        pce_lo=round(lo.pce, 2),
                        delta=round(delta, 2),
                        shared_molecules=shared,
                        differing_dims=dims,
                        note="; ".join(dims) if dims else "条件维度相同",
                    )
                )
                made += 1
                if made >= max_per_paper:
                    break
            if made >= max_per_paper:
                break

    pairs.sort(key=lambda p: -p.delta)
    return pairs


def device_coverage(records: list[DeviceRecord]) -> dict:
    """L3 基础覆盖度。"""
    total = len(records)
    with_pce = sum(1 for r in records if r.pce)
    composite = sum(1 for r in records if r.is_composite)
    return {
        "n_devices": total,
        "n_with_pce": with_pce,
        "n_composite_devices": composite,
        "pce_rate": round(with_pce / total, 3) if total else 0.0,
    }

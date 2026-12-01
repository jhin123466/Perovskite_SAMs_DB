"""L3/L4 抽取：让 LLM 从证据块里提出分子与器件记录，每条强制带证据锚。

三个 agent 分工（对应你原方案的 Scanner/Reasoner/Refiner，但加了约束层）:
    A. router   —— 判断块里有没有可提的东西，省 token（对应 Scanner）
    B. mol      —— 提分子：名字/SMILES/锚定基团/骨架（对应 Reasoner）
    C. device   —— 提器件：PCE/Voc/Jsc/FF + 条件 + 界面堆叠（对应 Reasoner）

关键设计取舍:
- **不让 LLM 算分子量、不算 InChIKey、不判锚定基团是否成立**，
  这些交给 RDKit 确定性算（validate.py）。LLM 只做"读文本"这件事，
  它擅长但不可靠的部分（算数、规则判定）全部剥离出去。
- **每条记录必须带 quote + line_start/line_end**，没有证据锚的记录直接丢，
  这是防 1PATAT-C3 那类张冠李戴的唯一硬闸门。
- 分子与器件分开抽、用 molecule_name 松耦合，避免"一篇论文一张大表"
  那种一错全错的耦合。
"""

from __future__ import annotations

import json
import logging
import re
from dataclasses import dataclass, field

from . import config, llm
from .segment import Chunk

log = logging.getLogger("samsx.extract")


# ═══════════════════════════════════════════════════════════
# A. Router：先判断值不值得花钱
# ═══════════════════════════════════════════════════════════

ROUTER_SYSTEM = """You are a triage filter for a materials-science literature database.

You receive ONE evidence chunk from a perovskite solar cell paper (markdown, converted from PDF).
Decide what kind of extractable content it contains. Be strict: most chunks are pure prose
and should be rejected.

Return JSON only:
{"has_molecule": true|false, "has_device": true|false, "reason": "<10 words"}

has_molecule = true only if the chunk names specific SAM / HTL / ETL / passivator MOLECULES
(e.g. "Me-4PACz", "2PACz", "C60-SAM", "TPT-P6"). Generic words like "SAM", "HTL",
"the molecule", "the monolayer" without an actual compound name do NOT count.

has_device  = true only if the chunk contains device performance numbers
(PCE / Voc / Jsc / FF) tied to a named device or architecture, or a device data table.

Both false for: introduction prose, references, acknowledgements, author lists,
figure captions without numbers, experimental prose that names no compound."""


_NUMERIC_CELL = re.compile(r"^[<>=~±+\-]?\d+(?:[.,]\d+)?(?:[eE][+-]?\d+)?%?$")


def _is_numeric_only_table(text: str) -> bool:
    """判断表格是否全是纯数字（无文字列头/无参数字）。

    真实器件表一定有 "PCE"、"Voc"、"J-V"、"Average" 这类词列头；
    XRD 坐标表、质谱峰位表则整片是数字。这类表送 LLM 是纯浪费。
    """
    lines = [ln for ln in text.splitlines() if ln.strip().startswith("|")]
    if len(lines) < 3:
        return False
    word_cells = 0
    num_cells = 0
    for ln in lines:
        s = ln.strip().strip("|")
        for cell in s.split("|"):
            c = cell.strip()
            if not c or c.startswith("---") or re.match(r"^[:\-\s]+$", c):
                continue
            if _NUMERIC_CELL.match(c):
                num_cells += 1
            elif re.search(r"[A-Za-z]{3,}", c):
                word_cells += 1
    total = word_cells + num_cells
    if total < 6:
        return False
    # 数字占比 >85% 且几乎没有可读列头 → 纯数值表
    return num_cells / total > 0.85 and word_cells < 3


def route_chunk(chunk: Chunk) -> dict:
    """返回 {has_molecule, has_device, reason}。"""
    if chunk.n_chars < 120:
        return {"has_molecule": False, "has_device": False, "reason": "too short"}

    # 纯规则预筛：明显没戏的块不烧 token
    text = chunk.text
    if chunk.section == "backmatter" and not chunk.mentions_sam:
        return {"has_molecule": False, "has_device": False, "reason": "backmatter"}

    # 纯数值表（XRD 坐标、质谱峰位、元素分析）：全篇没有单位/参数字，
    # 送 LLM 只会浪费 token，还会诱导它把坐标当性能数据。
    if chunk.kind == "table" and _is_numeric_only_table(text):
        return {"has_molecule": False, "has_device": False, "reason": "numeric-only table"}

    has_num_signal = any(k in text for k in ("PCE", "Voc", "VOC", "Jsc", "JSC", "FF", "%"))
    if not chunk.mentions_sam and not has_num_signal:
        return {"has_molecule": False, "has_device": False, "reason": "no signal"}

    if config.MOCK:
        return {
            "has_molecule": chunk.mentions_sam,
            "has_device": has_num_signal,
            "reason": "mock",
        }

    user = json.dumps(
        {
            "section": chunk.section,
            "kind": chunk.kind,
            "text": text[: config.MAX_CHARS_PER_CALL],
        },
        ensure_ascii=False,
    )
    res = llm.call_json(ROUTER_SYSTEM, user, max_tokens=2000,
                        mock_payload={"has_molecule": True, "has_device": True, "reason": "mock"})
    if not res.ok or not isinstance(res.data, dict):
        # 路由失败时保守放行，宁可多花 token 也不漏数据
        return {"has_molecule": chunk.mentions_sam, "has_device": has_num_signal,
                "reason": f"router_failed: {res.error}"}
    return {
        "has_molecule": bool(res.data.get("has_molecule")),
        "has_device": bool(res.data.get("has_device")),
        "reason": str(res.data.get("reason", ""))[:120],
    }


# ═══════════════════════════════════════════════════════════
# B. 分子抽取
# ═══════════════════════════════════════════════════════════

MOL_SYSTEM = r"""You extract SAM molecule records from perovskite solar cell literature
(markdown converted from PDF by MinerU).

OUTPUT: a JSON object {"molecules": [...]} — one object per distinct named molecule.

Each molecule object MUST have these fields:
  molecule_name       : str, the compound name EXACTLY as written in the text
  aliases             : [str], other spellings of the same molecule in this chunk (may be [])
  smiles              : str|null, ONLY if the SMILES literally appears in the text.
                        NEVER invent or reconstruct a SMILES from a name.
  smiles_origin       : "in_text" | "inferred" | "absent"
  role                : "main_SAM" | "co_adsorbent" | "additive" | "interlayer" | "reference" | "unknown"
  anchoring_group_text: str|null, the anchor as written, e.g. "-PO3H2", "phosphonic acid"
  backbone_text       : str|null, the core as written, e.g. "carbazole", "triphenylamine"
  homo_ev             : number|null
  lumo_ev             : number|null
  evidence:
      quote           : str, VERBATIM substring copied from the provided text, 20-400 chars,
                        that contains the molecule name. Must be an exact character-for-character
                        copy — it is used to verify you did not fabricate.
      line_start      : int, 1-based. The line in the source file where the quote starts.
                        The chunk's lines are given below; count using them.
      line_end        : int, 1-based inclusive.
  confidence          : "high" | "medium" | "low"

HARD RULES (violations make the record unusable):
1. Never emit a record without a valid `evidence.quote` that literally appears in the input.
2. Never fabricate a SMILES. If the paper does not print one, use null and smiles_origin="absent".
   A reconstructed-from-name SMILES is worse than null: it silently poisons the structure fields.
3. Do not merge different molecules. "2PACz" and "Me-4PACz" are two records, not one.
4. Do not include generic mentions. "the SAM", "the monolayer", "HTL" alone are not molecules.
5. If the chunk has nothing extractable, return {"molecules": []}.

Note on chemistry: names like "Me-4PACz", "2PACz", "4PADCB", "C60-SAM", "TPT-P6" are real
compounds here. Anchoring groups typically look like phosphonic acid (-PO3H2), carboxylic acid
(-COOH), sulfonic acid (-SO3H), silane, or catechol, and appear explicitly in the text."""


def extract_molecules(chunk: Chunk) -> list[dict]:
    """从一个证据块抽分子记录。返回已附加证据锚的原始记录列表。"""
    if config.MOCK:
        # mock 造两个不同分子，这样 L4 复合体系逻辑能被真正验证
        # （只造一个分子的话，复合器件会因"同篇唯一候选"兜底而失真）
        payload = {
            "molecules": [
                {
                    "molecule_name": "Mock-4PACz",
                    "aliases": [],
                    "smiles": None,
                    "smiles_origin": "absent",
                    "role": "main_SAM",
                    "anchoring_group_text": "-PO3H2",
                    "backbone_text": "carbazole",
                    "homo_ev": -5.4,
                    "lumo_ev": -2.1,
                    "evidence": {
                        "quote": chunk.text[:200],
                        "line_start": chunk.line_start,
                        "line_end": min(chunk.line_start + 2, chunk.line_end),
                    },
                    "confidence": "low",
                },
                {
                    "molecule_name": "Mock-glycine",
                    "aliases": ["Gly"],
                    "smiles": "NCC(=O)O",
                    "smiles_origin": "in_text",
                    "role": "co_adsorbent",
                    "anchoring_group_text": "-COOH",
                    "backbone_text": None,
                    "homo_ev": None,
                    "lumo_ev": None,
                    "evidence": {
                        "quote": chunk.text[:200],
                        "line_start": chunk.line_start,
                        "line_end": min(chunk.line_start + 2, chunk.line_end),
                    },
                    "confidence": "low",
                },
            ]
        }
        return _normalize_molecules(payload, chunk)

    user = json.dumps(
        {
            "paper_id": chunk.paper_id,
            "source": chunk.source,
            "section": chunk.section,
            "chunk_line_range": [chunk.line_start, chunk.line_end],
            "text": chunk.text[: config.MAX_CHARS_PER_CALL],
        },
        ensure_ascii=False,
    )
    res = llm.call_json(MOL_SYSTEM, user, max_tokens=12000)
    if not res.ok:
        log.warning("分子抽取失败 %s: %s", chunk.chunk_id, res.error)
        return []
    return _normalize_molecules(res.data, chunk)


def _normalize_molecules(payload, chunk: Chunk) -> list[dict]:
    if isinstance(payload, list):
        raw = payload
    elif isinstance(payload, dict):
        raw = payload.get("molecules") or []
    else:
        raw = []
    out = []
    for m in raw:
        if not isinstance(m, dict):
            continue
        ev = m.get("evidence") or {}
        rec = {
            "chunk_id": chunk.chunk_id,
            "paper_id": chunk.paper_id,
            "source": chunk.source,
            "section": chunk.section,
            "molecule_name": _clean_name(m.get("molecule_name")),
            "aliases": [str(a).strip() for a in (m.get("aliases") or []) if str(a).strip()],
            "smiles_raw": (m.get("smiles") or None),
            "smiles_origin": m.get("smiles_origin") or "absent",
            "role": m.get("role") or "unknown",
            "anchoring_group_text": m.get("anchoring_group_text"),
            "backbone_text": m.get("backbone_text"),
            "homo_ev": _num(m.get("homo_ev")),
            "lumo_ev": _num(m.get("lumo_ev")),
            "evidence_quote": (ev.get("quote") or "").strip(),
            "evidence_line_start": _int(ev.get("line_start")),
            "evidence_line_end": _int(ev.get("line_end")),
            "confidence": m.get("confidence") or "low",
        }
        # 名字为空或明显是泛称 → 丢，不留脏数据
        if not rec["molecule_name"] or len(rec["molecule_name"]) < 2:
            continue
        if rec["molecule_name"].lower() in {"sam", "sams", "htl", "etl", "molecule", "the sam"}:
            continue
        out.append(rec)
    return out


# ═══════════════════════════════════════════════════════════
# C. 器件抽取
# ═══════════════════════════════════════════════════════════

DEV_SYSTEM = r"""You extract photovoltaic device performance records from perovskite solar cell
literature (markdown converted from PDF).

OUTPUT: {"devices": [...]} — one object per distinct device/condition.

═══ CRITICAL: A DEVICE CAN CONTAIN SEVERAL MOLECULES ═══

Many papers use COMPOSITE interfaces: a main SAM plus a co-adsorbent (co-SAM),
or a SAM plus a precursor additive. "2PACz + glycine Co-SAM" is ONE device whose
interface has TWO molecules. You MUST list every molecule the interface uses.

For each molecule the device uses, emit a component with:
  name  : str, as written in the text
  role  : "main_SAM"        — the primary self-assembled monolayer
        | "co_adsorbent"    — added to the SAM solution alongside the main SAM
                              (co-SAM, co-adsorbent, mixed SAM partner, e.g. glycine,
                              3-APA, SA, 4Cl-BZS). It usually has its own anchoring group.
        | "additive"        — added to the perovskite precursor solution (not the SAM bath)
        | "interlayer"      — a distinct layer (PVK, PTAA, C60...) not a SAM component
        | "passivation"     — surface passivator applied after the perovskite
  ratio : str|null, molar/volume ratio if stated, e.g. "1:1", "9:1", "20%", "0.05 M"
  is_primary : bool, true for exactly ONE component — the main SAM (or the interlayer
               if the paper has no SAM)

If the paper compares pure 2PACz / pure glycine / Co-SAM, that is THREE devices:
  device A: components [{2PACz, main_SAM, primary}, ]          ← pure
  device B: components [{glycine, main_SAM, primary}, ]        ← pure
  device C: components [{2PACz, main_SAM, primary, 1:1},
                        {glycine, co_adsorbent, 1:1}]          ← composite

═══ DEVICE IDENTITY ═══
  stack_text     : str|null, device architecture as written, e.g. "ITO/SAM/perovskite/C60/BCP/Ag"
  pvsk_comp      : str|null, perovskite composition as written
  condition_label: str|null, SHORT label naming what distinguishes this device from the
                   others in the same paper, e.g. "0.09 cm2", "1.0 cm2 module", "with 3-APA"

═══ PERFORMANCE ═══
  pce            : number|null, percent (21.4 not 0.214)
  voc            : number|null, volts
  jsc            : number|null, mA/cm^2
  ff             : number|null, percent (81.0 not 0.81)
  area           : number|null, cm^2 — ACTIVE AREA of the device
  is_best        : bool, true if this is the champion/best device row
  is_average     : bool, true if these are averaged values (mean±std)

⚠️ AREA (面积) — 实测最容易漏的字段，务必主动找：
  面积**经常不在器件表里**，而写在 Experimental / Methods 段落，形式如
    "aperture area of 0.09 cm2" / "active area 0.04 cm²" / "mask area of 1.0 cm2"
    "device area was 0.1 cm2" / "1 cm × 1 cm" / "small-area cells (0.0625 cm2)"
  若本块是 Experimental/Methods 段或器件表，**必须主动搜索面积**并填入。
  表格里若有一列叫 Area / Active area / Aperture area / cm2，也取该列。
  真的没有才填 null —— 宁缺勿猜。

═══ PROCESS (optional, null when not stated — NEVER guess) ═══
  annealing_temp_c   : number|null
  solvent            : str|null, e.g. "DMF/DMSO"
  concentration_mM   : number|null, main SAM solution concentration
  interface_role     : "HTL" | "ETL" | "passivation" | "interlayer" | null

═══ EVIDENCE (required) ═══
  evidence:
      quote      : str, VERBATIM substring from the text (20-400 chars) containing these numbers
      line_start : int, 1-based
      line_end   : int, 1-based inclusive
  confidence     : "high" | "medium" | "low"

HARD RULES:
1. Never invent numbers or molecule names. Everything must appear in the provided text.
2. Quote must be a literal substring of the input.
3. Percentages: PCE and FF are on a 0-100 scale. If the text gives "0.81" for FF, output 81.0.
4. Do NOT compute PCE from Voc*Jsc*FF. Report only what is written.
5. A table row is one device record. Do not collapse a table into a single record.
   A paper comparing 5 molecule variants at 3 areas yields 15 device records, not 1.
6. Distinguish champion from average: if a row gives mean±std, set is_average=true
   and report the mean.
7. If no device numbers are present, return {"devices": []}."""


_DEV_NUM_FIELDS = ("pce", "voc", "jsc", "ff", "area",
                   "annealing_temp_c", "concentration_mM")
_DEV_STR_FIELDS = ("stack_text", "pvsk_comp", "condition_label", "solvent",
                   "interface_role")

# 成分角色值域。role 是「分子 × 器件」的属性，不是分子自身的属性
# —— 同一分子在纯器件里是 main_SAM，在复合器件里可能是 co_adsorbent。
#
# ⚠️ 大小写陷阱：模型常输出 "main_sam" / "Main SAM" / "CO-ADSORBENT"。
# 归一化时统一按小写比对，但**存回规范形式**（main_SAM 而非 main_sam），
# 否则下游 ROLE_ORDER / 统计全部对不上。
COMPONENT_ROLES = (
    "main_SAM", "co_adsorbent", "additive", "interlayer", "passivation", "unknown",
)

_ROLE_CANON = {r.lower(): r for r in COMPONENT_ROLES}
# 常见变体 → 规范名
_ROLE_ALIASES = {
    "main sam": "main_SAM",
    "main-sam": "main_SAM",
    "mainsam": "main_SAM",
    "main": "main_SAM",
    "primary_sam": "main_SAM",
    "sam": "main_SAM",
    "co_adsorbent": "co_adsorbent",
    "co-adsorbent": "co_adsorbent",
    "coadsorbent": "co_adsorbent",
    "co_sam": "co_adsorbent",
    "co-sam": "co_adsorbent",
    "cosam": "co_adsorbent",
    "co_adsorption": "co_adsorbent",
    "coadditive": "co_adsorbent",
    "additive": "additive",
    "precursor_additive": "additive",
    "interlayer": "interlayer",
    "inter_layer": "interlayer",
    "passivation": "passivation",
    "passivator": "passivation",
}


def canon_role(raw) -> str:
    """把模型给的 role 字符串规范成值域内的标准名。"""
    if not raw:
        return "unknown"
    s = str(raw).strip()
    low = s.lower()
    if low in _ROLE_CANON:
        return _ROLE_CANON[low]
    if low in _ROLE_ALIASES:
        return _ROLE_ALIASES[low]
    # 再去掉空格/下划线/连字符试一次
    squeezed = re.sub(r"[\s_\-]+", "", low)
    for k, v in _ROLE_ALIASES.items():
        if re.sub(r"[\s_\-]+", "", k) == squeezed:
            return v
    return "unknown"


def extract_devices(chunk: Chunk) -> list[dict]:
    if config.MOCK:
        payload = {
            "devices": [
                {
                    "condition_label": "0.09 cm2",
                    "stack_text": "ITO/SAM/perovskite/C60/BCP/Ag",
                    "pvsk_comp": "Cs0.05FA0.85MA0.10Pb(I0.95Br0.05)3",
                    "components": [
                        {"name": "Mock-4PACz", "role": "main_SAM",
                         "ratio": None, "is_primary": True},
                    ],
                    "pce": 21.4, "voc": 1.12, "jsc": 23.2, "ff": 81.0, "area": 0.09,
                    "is_best": True, "is_average": False,
                    "annealing_temp_c": 100, "solvent": "DMF/DMSO",
                    "concentration_mM": 1.0, "interface_role": "HTL",
                    "evidence": {"quote": chunk.text[:200],
                                 "line_start": chunk.line_start,
                                 "line_end": min(chunk.line_start + 2, chunk.line_end)},
                    "confidence": "low",
                },
                {
                    "condition_label": "Co-SAM 1:1, 0.09 cm2",
                    "stack_text": "ITO/SAM/perovskite/C60/BCP/Ag",
                    "pvsk_comp": "Cs0.05FA0.85MA0.10Pb(I0.95Br0.05)3",
                    "components": [
                        {"name": "Mock-4PACz", "role": "main_SAM",
                         "ratio": "1:1", "is_primary": True},
                        {"name": "Mock-glycine", "role": "co_adsorbent",
                         "ratio": "1:1", "is_primary": False},
                    ],
                    "pce": 23.1, "voc": 1.15, "jsc": 23.6, "ff": 82.0, "area": 0.09,
                    "is_best": True, "is_average": False,
                    "annealing_temp_c": 100, "solvent": "DMF/DMSO",
                    "concentration_mM": 1.0, "interface_role": "HTL",
                    "evidence": {"quote": chunk.text[:200],
                                 "line_start": chunk.line_start,
                                 "line_end": min(chunk.line_start + 2, chunk.line_end)},
                    "confidence": "low",
                },
            ]
        }
        return _normalize_devices(payload, chunk)

    user = json.dumps(
        {
            "paper_id": chunk.paper_id,
            "source": chunk.source,
            "section": chunk.section,
            "kind": chunk.kind,
            "chunk_line_range": [chunk.line_start, chunk.line_end],
            "text": chunk.text[: config.MAX_CHARS_PER_CALL],
        },
        ensure_ascii=False,
    )
    res = llm.call_json(DEV_SYSTEM, user, max_tokens=14000)
    if not res.ok:
        log.warning("器件抽取失败 %s: %s", chunk.chunk_id, res.error)
        return []
    return _normalize_devices(res.data, chunk)


def _normalize_devices(payload, chunk: Chunk) -> list[dict]:
    if isinstance(payload, list):
        raw = payload
    elif isinstance(payload, dict):
        raw = payload.get("devices") or []
    else:
        raw = []
    out = []
    for d in raw:
        if not isinstance(d, dict):
            continue
        ev = d.get("evidence") or {}
        rec = {
            "chunk_id": chunk.chunk_id,
            "paper_id": chunk.paper_id,
            "source": chunk.source,
            "section": chunk.section,
            "is_best": bool(d.get("is_best")),
            "is_average": bool(d.get("is_average")),
            "evidence_quote": (ev.get("quote") or "").strip(),
            "evidence_line_start": _int(ev.get("line_start")),
            "evidence_line_end": _int(ev.get("line_end")),
            "confidence": d.get("confidence") or "low",
            "components": _normalize_components(d),
        }
        for f in _DEV_NUM_FIELDS:
            rec[f] = _num(d.get(f))
        for f in _DEV_STR_FIELDS:
            v = d.get(f)
            rec[f] = str(v).strip() if v not in (None, "") else None
        # 一个数字都没有的记录没有价值
        if all(rec[k] is None for k in ("pce", "voc", "jsc", "ff")):
            continue
        out.append(rec)
    return out


def _normalize_components(d: dict) -> list[dict]:
    """规范化成分列表。

    兼容三种输入形态，因为模型有时不按 prompt 走：
      1. components: [{name, role, ratio, is_primary}]   ← 期望形态
      2. molecule_name + co_sam 两个平铺字段            ← 旧形态/退化
      3. molecule_name 单个字符串                        ← 最简形态
    """
    comps: list[dict] = []

    raw = d.get("components")
    if isinstance(raw, list):
        for c in raw:
            if isinstance(c, str):
                comps.append({"name": _clean_name(c), "role": "unknown",
                              "ratio": None, "is_primary": False})
                continue
            if not isinstance(c, dict):
                continue
            name = _clean_name(c.get("name") or c.get("molecule_name"))
            if not name:
                continue
            role = canon_role(c.get("role"))
            comps.append({
                "name": name,
                "role": role,
                "ratio": str(c.get("ratio")).strip() if c.get("ratio") else None,
                "is_primary": bool(c.get("is_primary")),
            })

    # 退化路径：旧字段
    if not comps:
        main = _clean_name(d.get("molecule_name"))
        if main:
            comps.append({"name": main, "role": "main_SAM",
                          "ratio": None, "is_primary": True})
        co = _clean_name(d.get("co_sam"))
        if co:
            comps.append({"name": co, "role": "co_adsorbent",
                          "ratio": None, "is_primary": False})

    # 保证恰好一个 is_primary：模型的标记不可靠时按角色优先级补
    if comps:
        prim = [c for c in comps if c["is_primary"]]
        if len(prim) != 1:
            for c in comps:
                c["is_primary"] = False
            order = {r: i for i, r in enumerate(
                ("main_SAM", "interlayer", "passivation", "co_adsorbent",
                 "additive", "unknown"))}
            best = min(comps, key=lambda c: order.get(c["role"], 99))
            best["is_primary"] = True
    return comps# ═══════════════════════════════════════════════════════════
# 工具函数
# ═══════════════════════════════════════════════════════════

def _clean_name(v) -> str | None:
    if v is None:
        return None
    s = str(v).strip().strip("*_`\"' ")
    s = " ".join(s.split())
    return s or None


def _num(v) -> float | None:
    if v is None or v == "":
        return None
    try:
        f = float(v)
    except (TypeError, ValueError):
        return None
    if f != f:  # NaN
        return None
    return f


def _int(v) -> int | None:
    if v is None:
        return None
    try:
        return int(v)
    except (TypeError, ValueError):
        try:
            return int(float(v))
        except (TypeError, ValueError):
            return None


# ═══════════════════════════════════════════════════════════
# 论文级调度
# ═══════════════════════════════════════════════════════════

@dataclass
class PaperExtraction:
    paper_id: str
    molecules: list[dict] = field(default_factory=list)
    devices: list[dict] = field(default_factory=list)
    routed: int = 0
    skipped: int = 0
    errors: list[str] = field(default_factory=list)

    def to_dict(self) -> dict:
        return {
            "paper_id": self.paper_id,
            "n_molecules": len(self.molecules),
            "n_devices": len(self.devices),
            "chunks_routed": self.routed,
            "chunks_skipped": self.skipped,
            "errors": self.errors,
        }


def extract_paper_context(chunks: list[Chunk]) -> dict:
    """从论文里抽一次「全局器件结构」，用于回填所有器件记录。

    ## 为什么必须单独做这件事

    实测单篇 18 条器件里 **arch 只有 1 条有值（6%）**，根因是级联失败：

        arch ← 从 stack_text 推导（devices.normalize_stack）
        stack_text ← 逐块抽，只有 2/18 有值
        因为器件表只有数字列，堆叠结构写在摘要/实验段的叙述里

    同一篇论文的所有器件共享同一个堆叠结构，逐块抽必然大量为空。
    正确做法：先用摘要 + 实验段（这些块最可能有完整结构描述）抽一次，
    作为全文默认值，再回填到没填的器件记录上。

    ## 成本

    每篇 +1 次调用（约 +1%）。相比 arch 从 6% 提到 80%+，非常值。

    返回 {"stack_text": str|None, "arch": str|None, "area": float|None}
    """
    # 挑最可能写器件结构的块：abstract / experimental / method / results 开头
    #   —— 摘要常写 "ITO/SAM/perovskite/C60/BCP/Ag"
    #   —— 实验段常写 "aperture area of 0.09 cm2"
    prefer = ("abstract", "method", "results", "front")
    cand: list[Chunk] = []
    for want in prefer:
        for c in chunks:
            if c.section == want and c.kind == "text" and c.n_chars > 120:
                cand.append(c)
                if len(cand) >= 3:
                    break
        if len(cand) >= 3:
            break

    if not cand:
        # 兜底：正文最长的两块
        cand = sorted((c for c in chunks if c.kind == "text" and c.n_chars > 200),
                      key=lambda c: -c.n_chars)[:2]
    if not cand:
        return {"stack_text": None, "arch": None, "area": None}

    excerpt = "\n\n".join(
        f"[{c.chunk_id} | section={c.section}]\n{c.text[:2600]}" for c in cand)

    system = (
        "You read materials-science papers and report the OVERALL device stack "
        "and active area that apply to the whole paper. Output JSON only."
    )
    user = f"""From these excerpts of ONE paper, report the device structure and area
that are common to the paper's devices.

EXCERPTS:
{excerpt}

Return JSON:
{{
  "stack_text": "full layer sequence as written, e.g. ITO/MeO-2PACz/perovskite/C60/BCP/Ag",
  "arch": "nip" | "pin" | "inverted" | "regular" | null,
  "area": number|null,        // active/aperture area in cm2, if stated anywhere
  "area_text": "verbatim phrase about area, e.g. 'aperture area of 0.09 cm2'" | null,
  "evidence_quote": "VERBATIM substring (20-300 chars) containing the stack or area"
}}

RULES:
- Only report what appears in the excerpts. If a layer sequence is not written out,
  set stack_text=null. NEVER invent layers.
- arch: "pin"/"inverted" for NiOx or SAM-bottom devices, "nip"/"regular" for TiO2/SnO2-bottom.
  Judge from the actual layer order if stated in stack_text.
- area: search actively for "aperture area", "active area", "device area", "mask area",
  "cm2", "cm²". This is the field most often missed — look carefully.
- If neither stack nor area appears, return all nulls."""

    res = llm.call_json(system, user, max_tokens=3000,
                    mock_payload={"stack_text": "ITO/SAM/perovskite/C60/BCP/Ag",
                                  "arch": "pin", "area": 0.09,
                                  "evidence_quote": "mock"})
    if not res.ok or not isinstance(res.data, dict):
        return {"stack_text": None, "arch": None, "area": None}

    d = res.data
    stack = d.get("stack_text")
    arch = d.get("arch")
    area = d.get("area")
    # arch 若模型没给但 stack_text 有，用代码推导（代码比模型更可靠）
    if stack and not arch:
        from .devices import normalize_stack

        arch = normalize_stack(stack).get("arch")
    try:
        area = float(area) if area not in (None, "", "null") else None
    except (TypeError, ValueError):
        area = None
    return {"stack_text": stack or None, "arch": arch or None, "area": area}


def _backfill_context(devices: list[dict], ctx: dict) -> int:
    """把论文级上下文回填到缺字段的器件上。返回回填条数。

    只填空值，不覆盖模型已经抽到的（逐块抽更精确，尤其是条件差异大的器件）。
    """
    if not ctx:
        return 0
    stack, area = ctx.get("stack_text"), ctx.get("area")
    n = 0
    for d in devices:
        touched = False
        if stack and not d.get("stack_text"):
            d["stack_text"] = stack
            touched = True
        if area is not None and d.get("area") is None:
            d["area"] = area
            touched = True
        if touched:
            n += 1
    return n


def extract_paper(paper, chunks: list[Chunk], *, budget_chunks: int = 60) -> PaperExtraction:
    """跑一篇论文的所有证据块。

    budget_chunks 限制单篇最多送多少个块给 LLM —— 465 篇里有个别 60 页的
    长文，全送会失控。排序策略见 _rank_score。
    """
    result = PaperExtraction(paper_id=paper.paper_id)

    # ① 先抽论文级上下文（器件结构 + 面积），用于回填
    #    这一步解决 arch 6% / area 0% 的级联失败
    ctx = extract_paper_context(chunks)

    scored = sorted(chunks, key=lambda c: -_rank_score(c))

    for chunk in scored[:budget_chunks]:
        try:
            route = route_chunk(chunk)
        except Exception as exc:  # noqa: BLE001
            result.errors.append(f"{chunk.chunk_id}: route {exc}")
            continue

        if not (route.get("has_molecule") or route.get("has_device")):
            result.skipped += 1
            continue
        result.routed += 1

        if route.get("has_molecule"):
            try:
                result.molecules.extend(extract_molecules(chunk))
            except Exception as exc:  # noqa: BLE001
                result.errors.append(f"{chunk.chunk_id}: mol {exc}")
        if route.get("has_device"):
            try:
                result.devices.extend(extract_devices(chunk))
            except Exception as exc:  # noqa: BLE001
                result.errors.append(f"{chunk.chunk_id}: dev {exc}")

    # ② 回填论文级上下文（只填空白字段）
    n_bf = _backfill_context(result.devices, ctx)
    if n_bf:
        result.errors.append(f"context_backfill:{n_bf}")

    return result


# 器件性能/分子参数的强信号词。表格里没有这些词的，基本是 XRD 坐标、
# 元素分析、质谱峰位这类无关数据，不该占 budget。
_DEVICE_SIGNALS = (
    "pce", "voc", "jsc", "ff", "efficiency", "fill factor",
    "power conversion", "ma/cm", "v oc", "j sc",
)
_MOL_SIGNALS = (
    "homo", "lumo", "dipole", "anchoring", "phosphonic", "carboxyl",
    "synthes", "nmr", "1h", "13c", "ms (", "hrms", "yield",
)


def _rank_score(c: Chunk) -> float:
    """证据块的期望价值打分。分数越高越先送 LLM。

    设计动机：一篇 60 页论文能切出 200+ 块，budget 只有 ~60。
    按"是不是表格"排序会让满篇 XRD 坐标表把器件数据表挤掉，
    所以要按**内容里有没有器件/分子信号**排，而不是按形式。
    """
    if c.n_chars < 60:
        return -999.0

    low = c.text.lower()
    score = 0.0

    # 强信号：直接命中器件参数或分子参数
    dev_hits = sum(1 for k in _DEVICE_SIGNALS if k in low)
    mol_hits = sum(1 for k in _MOL_SIGNALS if k in low)
    score += dev_hits * 3.0
    score += mol_hits * 2.0

    # SAM 关键词
    if c.mentions_sam:
        score += 2.5

    # 形式加权（弱）：表格通常数据密度高，但必须叠加信号才有分量
    if c.kind == "table":
        score += 1.5 if (dev_hits or mol_hits) else -2.0
    elif c.kind == "caption":
        score += 0.5 if dev_hits else -0.5

    # 章节加权：方法/结果里才有数据，引言/后置内容基本没有
    if c.section in ("method", "results"):
        score += 1.5
    elif c.section in ("backmatter", "reference"):
        score -= 5.0

    # 长度：太短信息不足，太长稀释注意力
    if c.n_chars < 200:
        score -= 1.5
    elif c.n_chars > 5000:
        score -= 1.0

    return score


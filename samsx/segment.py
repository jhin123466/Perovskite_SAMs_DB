"""L0 corpus + L1 evidence：从 markdown 建立可回查的证据块。

设计要点（为什么这样做）:
- markdown 由 MinerU 转出，标题层级只有一级 `#`，H2/H3 大多丢失，
  所以不能只靠标题切章节，要叠加行内启发式（全大写行、编号小标题、
  Results/Discussion 等关键词）。
- 每块必须带 (file, line_start, line_end, char_start, char_end)，
  后续任何 LLM 抽出的字段都要指回这里，否则无法验证 —— 这是
  对抗 1PATAT-C3 那类"SMILES 张冠李戴"的唯一硬手段。
"""

from __future__ import annotations

import hashlib
import logging
import re
from dataclasses import asdict, dataclass, field
from pathlib import Path

from . import config
from .config import SECTION_HINTS, SAM_KEYWORDS

log = logging.getLogger("samsx.segment")

# ── 数据结构 ──────────────────────────────────────────────


@dataclass
class Paper:
    """L0：一篇论文的语料条目。"""

    paper_id: str          # 目录名，如 10.1021_acs.jpclett.4c01264
    doi: str               # 尽量规范化后的 DOI，失败则留原始串
    publisher: str         # acs / aaas / wiley / ...
    year: int | None
    title: str
    main_path: str
    si_paths: list[str] = field(default_factory=list)
    n_main_chars: int = 0
    n_si_chars: int = 0
    has_main: bool = False
    sam_keyword_hits: int = 0

    def to_dict(self) -> dict:
        return asdict(self)


@dataclass
class Chunk:
    """L1：证据块。所有抽取结果必须指回这里。"""

    chunk_id: str
    paper_id: str
    source: str            # main | si1 | si2 ...
    section: str           # abstract/method/table/results/... 或 unknown
    kind: str              # text | table | caption
    file: str
    line_start: int        # 1-based, inclusive
    line_end: int          # 1-based, inclusive
    char_start: int
    char_end: int
    text: str
    n_chars: int = 0
    mentions_sam: bool = False
    table_rows: int = 0

    def to_dict(self) -> dict:
        return dict(asdict(self), text=self.text)

    def brief(self, limit: int = 300) -> dict:
        """给 LLM 的精简形式（不含全文，省 token）。"""
        d = asdict(self)
        d.pop("text", None)
        d["preview"] = self.text[:limit]
        return d


# ── 论文发现与元数据 ──────────────────────────────────────

_DOI_RE = re.compile(r"(10\.\d{4,9}/[-._;()/:a-zA-Z0-9]+)")
_YEAR_RE = re.compile(r"\b(19|20)\d{2}\b")


def _normalize_doi_from_dirname(name: str) -> str:
    """MinerU 目录名把 DOI 的 / 换成 _：10.1021_acs.jpclett.4c01264。"""
    m = _DOI_RE.search(name)
    if m:
        return m.group(1).replace("_", "/", 1)
    # 无 10.xxxx 前缀的情况，把第一个下划线还原成斜杠
    return name.replace("_", "/", 1)


def _extract_title(text: str) -> str:
    for line in text.splitlines()[:80]:
        s = line.strip()
        if s.startswith("# "):
            return s[2:].strip()
    # 兜底：第一个非空、非图片、长度合理的行
    for line in text.splitlines()[:40]:
        s = line.strip()
        if 20 <= len(s) <= 300 and not s.startswith("!") and not s.startswith("Cite"):
            return s
    return ""


def _extract_year(text: str, dirname: str) -> int | None:
    """从正文前 60 行找出版年份。

    坑：不能用"最靠前的 20xx"——正文里常出现 "2050 年目标"、引用编号、
    器件编号（如 2030）等。所以：
      1. 先看目录名里的年份（DOI 里常带，如 10.1016_j.matt.2024.02.004）
      2. 再在正文头部找 "Received/Accepted/Published/Copyright © YYYY"
      3. 最后退化到头部 20xx 的众数，且限制在合理区间
    """
    now_year = 2026
    lo, hi = 1990, now_year + 1

    # 1) 目录名里的 4 位年份
    for m in re.finditer(r"(19|20)(\d{2})", dirname):
        y = int(m.group(0))
        if lo <= y <= hi:
            return y

    head = "\n".join(text.splitlines()[:60])

    # 2) 出版信息行（最可靠）
    pat = re.compile(
        r"(?:Received|Accepted|Published|Revised|Online)\D{0,20}"
        r"(19|20)\d{2}|©\s*(19|20)\d{2}|Copyright\s*(?:©\s*)?(19|20)\d{2}",
        re.I,
    )
    years = [int(m.group(0)[-4:]) for m in pat.finditer(head)]
    years = [y for y in years if lo <= y <= hi]
    if years:
        return max(years)

    # 3) 头部 4 位年份的众数（不要"最大"，避免 2050 目标/编号污染）
    cands = [int(y) for y in re.findall(r"\b(19\d{2}|20[0-2]\d)\b", head)]
    cands = [y for y in cands if lo <= y <= hi]
    if cands:
        from collections import Counter

        return Counter(cands).most_common(1)[0][0]
    return None


def _keyword_hits(text: str) -> int:
    low = text.lower()
    return sum(low.count(k.lower()) for k in SAM_KEYWORDS)


def load_research_list(path: Path | None = None) -> set[str] | None:
    """读论文清单 CSV，返回允许抽取的 paper_id 集合。

    清单来自微信语料去重（443 篇纯 research，综述单列在另一个文件）。
    返回 None 表示清单不可用 —— 此时放行全部目录，但会记 WARNING，
    因为抽综述是纯浪费（它们没有器件数据，只会污染统计）。

    paper_id 的对应规则：CSV 的 `file` 去掉 .pdf 后缀就是 markdown 目录名。
    """
    path = path or config.RESEARCH_LIST_CSV
    if not path or not Path(path).exists():
        log.warning("论文清单不存在(%s)，将抽取全部 markdown 目录", path)
        return None
    try:
        import csv

        ids: set[str] = set()
        with Path(path).open("r", encoding="utf-8-sig", newline="") as f:
            for row in csv.DictReader(f):
                fn = (row.get("file") or "").strip()
                if fn.lower().endswith(".pdf"):
                    fn = fn[:-4]
                if fn:
                    ids.add(fn)
        return ids or None
    except Exception as exc:  # noqa: BLE001
        log.warning("论文清单读取失败(%s)，放行全部", exc)
        return None


def discover_papers(markdown_root: Path, limit: int | None = None,
                    allowed: set[str] | None = None) -> list[Paper]:
    """扫描 markdown/<publisher>/<paper_id>/{main,si*}.md。

    allowed 非空时只收清单内的论文；清单外的记一条 log 便于核对。
    """
    papers: list[Paper] = []
    skipped: list[str] = []
    if not markdown_root.exists():
        return papers

    for pub_dir in sorted(p for p in markdown_root.iterdir() if p.is_dir()):
        for paper_dir in sorted(p for p in pub_dir.iterdir() if p.is_dir()):
            if allowed is not None and paper_dir.name not in allowed:
                if any(paper_dir.glob("main.md")) or any(paper_dir.glob("si*.md")):
                    skipped.append(paper_dir.name)
                continue
            mains = sorted(paper_dir.glob("main.md"))
            sis = sorted(paper_dir.glob("si*.md"))
            # 有些目录只有 SI 没有 main，也收（SI 里常有合成与器件表）
            if not mains and not sis:
                continue
            main_path = mains[0] if mains else None
            main_text = main_path.read_text(encoding="utf-8", errors="ignore") if main_path else ""
            si_text = "".join(
                p.read_text(encoding="utf-8", errors="ignore") for p in sis
            )
            combined = main_text + si_text

            papers.append(
                Paper(
                    paper_id=paper_dir.name,
                    doi=_normalize_doi_from_dirname(paper_dir.name),
                    publisher=pub_dir.name,
                    year=_extract_year(combined, paper_dir.name),
                    title=_extract_title(main_text) or _extract_title(si_text),
                    main_path=str(main_path) if main_path else "",
                    si_paths=[str(p) for p in sis],
                    n_main_chars=len(main_text),
                    n_si_chars=len(si_text),
                    has_main=bool(main_path),
                    sam_keyword_hits=_keyword_hits(combined),
                )
            )
            if limit and len(papers) >= limit:
                return papers

    if allowed is not None:
        log.info("清单过滤：收 %d 篇，跳过清单外 %d 篇（多为综述）",
                 len(papers), len(skipped))
        if skipped:
            log.info("跳过样例: %s", ", ".join(sorted(skipped)[:5]))
    return papers


# ── 章节识别 ──────────────────────────────────────────────

_NUMBERED_HEAD = re.compile(r"^\s*(?:\d+(?:\.\d+)*)[.)]?\s+[A-Z][A-Za-z].{0,80}$")
# 标题编号前缀：`1.` `2.3.` `IV.` `A)` `(1)` —— 剥掉后再匹配 SECTION_HINTS。
# 新语料 58% 的论文用这种编号标题，不剥就整篇 section 停在 front。
_HEAD_NUMBER_PREFIX = re.compile(
    r"^\s*(?:\(?\d+(?:\.\d+)*(?:[.)])?\)?|[IVXLC]+[.)]|[A-Z][.)])\s+", re.I)

# SECTION_HINTS → 归一化 section 名。分不清具体名字的合并到三类：
#   method  = 能产出合成/器件参数的章节
#   results = 器件性能数据主战场
#   backmatter = 参考文献/致谢/SI 清单，抽取时要降权
_HINT_TO_SECTION = {
    "method": "method", "experimental": "method", "experimental section": "method",
    "experimental methods": "method", "device fabrication": "method",
    "device preparation": "method", "film preparation": "method",
    "synthesis": "method", "characterization": "method",
    "materials and methods": "method", "methods": "method",
    "result": "results", "discussion": "results",
    "reference": "backmatter", "acknowledg": "backmatter",
    "associated content": "backmatter", "author information": "backmatter",
    "supporting information": "backmatter", "supplementary": "backmatter",
}
_TABLE_CAPTION = re.compile(r"^\s*\*{0,2}(Table\s+S?\d+[.:]?|表\s*\d+)", re.I)
_FIG_CAPTION = re.compile(r"^\s*\*{0,2}(Figure\s+S?\d+[.:|]?|Fig\.?\s*S?\d+[.:|]?)", re.I)
_PIPE_ROW = re.compile(r"^\s*\|")
# MinerU 残留的 HTML 包装：<details>/<summary>/</details> 等单行标签，
# 本身无信息，但会打断正文块，必须当空行处理
_HTML_NOISE = re.compile(r"^\s*</?(details|summary|div|span|p|br|img|table|tr|td)[^>]*>\s*$", re.I)
# 图片引用行：![](images/xxx.jpg) —— 无文本信息，跳过
_IMG_LINE = re.compile(r"^\s*!\[[^\]]*\]\([^)]*\)\s*$")


def _classify_section(line: str) -> str | None:
    """标题行 → section 名。返回 None 表示「不改变当前 section」。

    ## 为什么要剥编号前缀

    新语料（MinerU 2.6.6）把章节标题保留成论文原样的编号形式，
    实测 **254/441 篇（58%）** 是这种：

        # 1. Introduction
        # 2. Results and Discussion
        # 3. Conclusion

    旧实现直接 `s.startswith(hint)`，`"1. introduction"` 不以 `introduction`
    开头 → 全部返回 None → 整篇 section 停在 `front`，
    连带 `_rank_score` 里 `section in ("method","results")` 的 +1.5 加权全失效，
    排序退化成「只看关键词命中」，器件表容易被挤掉。

    剥掉 `1.` / `2.3.` / `IV.` / `A.` 之类前缀后再匹配。
    """
    s = line.strip().lstrip("#").strip()
    if not s or len(s) > 90:
        return None

    # 剥编号前缀：1. / 2.3 / 2.3. / IV. / A. / (1)
    s = _HEAD_NUMBER_PREFIX.sub("", s).strip()
    low = s.lower()
    if not low:
        return None

    for hint in SECTION_HINTS:
        if low.startswith(hint) or hint == low:
            return _HINT_TO_SECTION.get(hint, hint)
    return None


def segment_paper(paper: Paper, max_chars: int = 4000) -> list[Chunk]:
    """把一篇论文切成证据块。

    切分顺序：先按行扫描判定 section 与块类型（表格/图注/正文），
    再把同 section 连续正文按 max_chars 合并或切分。表格块保持完整不切，
    因为行列关系一旦断开就无法复原。
    """
    chunks: list[Chunk] = []
    sources = []
    if paper.main_path:
        sources.append(("main", Path(paper.main_path)))
    for i, sp in enumerate(paper.si_paths, start=1):
        sources.append((f"si{i}", Path(sp)))

    for source_name, path in sources:
        if not path.exists():
            continue
        raw = path.read_text(encoding="utf-8", errors="ignore")
        chunks.extend(
            _segment_file(
                paper_id=paper.paper_id,
                source=source_name,
                path=path,
                raw=raw,
                max_chars=max_chars,
            )
        )
    return chunks


def _segment_file(
    paper_id: str, source: str, path: Path, raw: str, max_chars: int
) -> list[Chunk]:
    lines = raw.splitlines()
    # 行号 → 字符偏移
    offsets: list[int] = []
    pos = 0
    for line in lines:
        offsets.append(pos)
        pos += len(line) + 1

    out: list[Chunk] = []
    section = "front"
    buf: list[tuple[int, str]] = []   # (line_idx0, text)
    buf_kind = "text"

    def flush(kind: str | None = None, section_override: str | None = None):
        nonlocal buf, buf_kind
        if not buf:
            return
        start_i, end_i = buf[0][0], buf[-1][0]
        text = "\n".join(t for _, t in buf).strip()
        if not text:
            buf = []
            return
        cs = offsets[start_i]
        ce = offsets[end_i] + len(lines[end_i])
        k = kind or buf_kind
        body = Chunk(
            chunk_id=f"{paper_id}:{source}:{len(out):04d}",
            paper_id=paper_id,
            source=source,
            section=section_override or section,
            kind=k,
            file=str(path),
            line_start=start_i + 1,
            line_end=end_i + 1,
            char_start=cs,
            char_end=ce,
            text=text,
            n_chars=len(text),
            mentions_sam=_keyword_hits(text) > 0,
            table_rows=sum(1 for _, t in buf if _PIPE_ROW.match(t)),
        )
        out.append(body)
        buf = []

    i = 0
    while i < len(lines):
        line = lines[i]
        stripped = line.strip()

        # 空行：仅当缓冲已够长时 flush，避免碎片
        if not stripped:
            i += 1
            continue

        # HTML 残留标签 / 纯图片行：当空白处理，不打断正文
        if _HTML_NOISE.match(line) or _IMG_LINE.match(line):
            i += 1
            continue

        heading = line.lstrip()
        if heading.startswith("#"):
            flush()
            sec = _classify_section(heading)
            if sec:
                section = sec
            # 未识别的标题**不改变 section**：MinerU 常把版面装饰、期刊页眉、
            # 图注标题也标成 #，若照单全收会出现 "measurement report" 这种
            # 伪 section 把真章节切碎。沿用上一个已知 section 更安全。
            buf.append((i, line))
            i += 1
            continue

        # 表格：连续的 | 行 + 可选前后 caption
        if _PIPE_ROW.match(line):
            flush()
            j = i
            while j < len(lines) and _PIPE_ROW.match(lines[j]):
                j += 1
            block = [(k, lines[k]) for k in range(i, j)]
            buf = block
            buf_kind = "table"
            flush()
            buf_kind = "text"
            i = j
            continue

        # HTML 表格
        if stripped.lower().startswith("<table"):
            flush()
            j = i
            while j < len(lines) and "</table>" not in lines[j].lower():
                j += 1
            block = [(k, lines[k]) for k in range(i, min(j + 1, len(lines)))]
            buf = block
            buf_kind = "table"
            flush()
            buf_kind = "text"
            i = j + 1
            continue

        # 表格/图注：**独立成块**，不吞后面的正文。
        # 图注往往跨多行（"Fig. 2." 一行 + 描述若干行），往后吃到空行/下一个块边界为止。
        if _TABLE_CAPTION.match(stripped) or _FIG_CAPTION.match(stripped):
            flush()
            j = i + 1
            cap_lines = [(i, line)]
            cap_chars = len(line)
            while j < len(lines) and cap_chars < 1200:
                nxt = lines[j]
                ns = nxt.strip()
                if not ns:
                    break
                if (ns.startswith("#") or _PIPE_ROW.match(nxt)
                        or _TABLE_CAPTION.match(ns) or _FIG_CAPTION.match(ns)
                        or ns.lower().startswith("<table")
                        or _HTML_NOISE.match(nxt)):
                    break
                cap_lines.append((j, nxt))
                cap_chars += len(nxt) + 1
                j += 1
            buf = cap_lines
            buf_kind = "caption"
            flush()
            buf_kind = "text"
            i = j
            continue

        buf.append((i, line))
        # 长度够了就切
        cur_len = sum(len(t) + 1 for _, t in buf)
        if cur_len >= max_chars:
            flush()
        i += 1

    flush()
    return out


def table_to_rows(chunk: Chunk) -> list[dict]:
    """L2：把 table 型 chunk 拆成行字典。保留行号便于回溯。"""
    rows: list[dict] = []
    if chunk.kind != "table":
        return rows

    if chunk.text.lstrip().lower().startswith("<table"):
        rows = _html_table_rows(chunk)
        return rows

    pipe_lines = [ln for ln in chunk.text.splitlines() if _PIPE_ROW.match(ln)]
    if not pipe_lines:
        return rows

    def cells(line: str) -> list[str]:
        s = line.strip()
        s = s[1:] if s.startswith("|") else s
        s = s[:-1] if s.endswith("|") else s
        return [c.strip() for c in s.split("|")]

    header = cells(pipe_lines[0])
    # 分隔行 |---|---|
    body_lines = [
        ln for ln in pipe_lines[1:] if not re.match(r"^\s*\|[\s:\-|]+\|\s*$", ln)
    ]
    for k, ln in enumerate(body_lines):
        vals = cells(ln)
        if len(vals) < 2 or not any(vals):
            continue
        rec = {
            "chunk_id": chunk.chunk_id,
            "paper_id": chunk.paper_id,
            "source": chunk.source,
            "section": chunk.section,
            "row_line": chunk.line_start + 1 + k + (0 if len(pipe_lines) == len(body_lines) + 1 else 0),
            "header": header,
            "cells": vals,
        }
        if len(vals) == len(header):
            rec["as_dict"] = dict(zip(header, vals))
        else:
            rec["as_dict"] = {}
        rows.append(rec)
    return rows


def _html_table_rows(chunk: Chunk) -> list[dict]:
    rows = []
    tr_blocks = re.findall(r"<tr[^>]*>(.*?)</tr>", chunk.text, re.S | re.I)
    parsed = []
    for tr in tr_blocks:
        tds = re.findall(r"<t[dh][^>]*>(.*?)</t[dh]>", tr, re.S | re.I)
        vals = [re.sub(r"<[^>]+>", "", t).strip() for t in tds]
        if vals:
            parsed.append(vals)
    if not parsed:
        return rows
    header = parsed[0]
    for k, vals in enumerate(parsed[1:]):
        rec = {
            "chunk_id": chunk.chunk_id,
            "paper_id": chunk.paper_id,
            "source": chunk.source,
            "section": chunk.section,
            "row_line": chunk.line_start + k,
            "header": header,
            "cells": vals,
            "as_dict": dict(zip(header, vals)) if len(vals) == len(header) else {},
        }
        rows.append(rec)
    return rows


def chunk_fingerprint(chunk: Chunk) -> str:
    """证据块内容指纹，用于断点续跑时判断是否已处理。"""
    h = hashlib.sha256()
    h.update(chunk.paper_id.encode())
    h.update(chunk.source.encode())
    h.update(chunk.text.encode())
    return h.hexdigest()[:16]

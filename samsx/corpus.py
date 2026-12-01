"""语料适配层：把两种目录布局统一成 `Paper`。

## 为什么需要这一层

项目里同时存在两套 MinerU 产物，目录布局完全不同：

| | 旧语料（2026-06 起，MinerU API） | 新语料（2026-11-25，MinerU 2.6.6 本地） |
|---|---|---|
| 根目录 | `00_data_extraction/data/markdown/` | `AI_lab_project/data/paper_data/` |
| 层级 | `<publisher>/<paper_id>/{main.md,si*.md}` | `<paper_id>/txt/<paper_id>.md` |
| SI | `si1.md` 独立文件 | **没有**（442 行批量清单里 0 个 `_si.pdf`） |
| 图注 | 无结构化 | `captions.json` + `content_list.json` |
| 图片 | `images/` 仅 190/465 篇保存 | `images/` 441/441 篇 + 组图 231 张 |

新语料正文质量更好（`-m txt` 避免 OCR 丢字母）、图注和组图齐全，
但**漏转换了 SI**；而 SI 里装着 26.8% 的 PCE 数据（实测 2043 次提及）。
所以正确用法是**混合挂载**：正文取新语料、SI 取旧语料。

## 混合挂载的实际收益（441 篇实测）

- 只用新语料：300/441 篇的 SI 内容全丢
- 混合挂载后：正文 441 篇 + SI 300 篇，单篇平均字符数从 52k → 182k

## 判定顺序

`discover_papers(root)` 自动识别布局，不猜：
  1. `root/<sub>/txt/<sub>.md` 存在 → paper_data 布局
  2. `root/<pub>/<sub>/main.md` 存在 → legacy 布局
  3. 都不认 → 返回空并记 WARNING（不静默返回，避免"跑完 0 篇"这种哑失败）
"""

from __future__ import annotations

import logging
import re
from pathlib import Path

from . import config

log = logging.getLogger("samsx.corpus")

# ── 旧语料 SI 索引（进程内缓存，避免每篇都扫一遍 465 个目录）──
_legacy_si_index: dict[str, list[Path]] | None = None
# ── SI 补充目录索引（手动补转的那批）──
_supplement_si_index: dict[str, list[Path]] | None = None


def _build_legacy_si_index(root: Path | None = None) -> dict[str, list[Path]]:
    """建 paper_id → [si1.md, si2.md, ...] 索引。"""
    global _legacy_si_index
    if _legacy_si_index is not None:
        return _legacy_si_index

    idx: dict[str, list[Path]] = {}
    root = root or config.LEGACY_MARKDOWN_ROOT
    if root and root.exists():
        for pub in root.iterdir():
            if not pub.is_dir():
                continue
            for paper in pub.iterdir():
                if not paper.is_dir():
                    continue
                sis = sorted(paper.glob("si*.md"))
                if sis:
                    idx[paper.name] = sis
    _legacy_si_index = idx
    log.info("旧语料 SI 索引：%d 篇有 SI（根=%s）", len(idx), root)
    return idx


def reset_legacy_index() -> None:
    """测试用：丢掉缓存。"""
    global _legacy_si_index
    _legacy_si_index = None


def legacy_si_for(paper_id: str) -> list[Path]:
    """取某篇论文的 SI 文件。

    来源有三级，按优先级：
      1. 旧语料 `00_data_extraction/data/markdown/<pub>/<paper>/si*.md`
      2. SI 补充目录 `_scratch/si_supplement/<paper>/si*.md`
         （为新语料漏转而单独补转的，如 docx 格式的 Wiley SI）
    都没有则返回空列表。
    """
    found = list(_build_legacy_si_index().get(paper_id) or [])
    if found:
        return found
    return list(_build_supplement_si_index().get(paper_id) or [])


def _build_supplement_si_index() -> dict[str, list[Path]]:
    """建 SI 补充目录索引（手动补转的那批）。"""
    global _supplement_si_index
    if _supplement_si_index is not None:
        return _supplement_si_index

    idx: dict[str, list[Path]] = {}
    root = config.SI_SUPPLEMENT_ROOT
    if root and root.exists():
        for paper_dir in root.iterdir():
            if not paper_dir.is_dir():
                continue
            sis = sorted(paper_dir.glob("si*.md"))
            if sis:
                idx[paper_dir.name] = sis
    _supplement_si_index = idx
    if idx:
        log.info("SI 补充目录：%d 篇（根=%s）", len(idx), root)
    return idx


def reset_legacy_index() -> None:
    """测试用：丢掉缓存。"""
    global _legacy_si_index, _supplement_si_index
    _legacy_si_index = None
    _supplement_si_index = None


# ── 布局探测 ──────────────────────────────────────────────

def detect_layout(root: Path | None = None) -> str:
    """返回 'paper_data' | 'legacy' | 'unknown'。

    只看**目录结构**，不读文件内容——探测要快，441 篇不能靠逐篇试读。

    两种布局的层级不同，必须分别探：
        paper_data:  <root>/<paper_id>/txt/<paper_id>.md     ← 1 层
        legacy:      <root>/<publisher>/<paper_id>/main.md   ← 2 层
    所以先探 1 层（新语料），不对再下探 2 层（旧语料）。
    早期版本只探 1 层，导致旧语料根被判 unknown。
    """
    root = root or config.CORPUS_ROOT
    if not root or not root.exists():
        return "unknown"

    dirs = sorted(p for p in root.iterdir() if p.is_dir())
    if not dirs:
        return "unknown"

    # ① 1 层：paper_data 布局
    for d in dirs[:40]:
        if (d / "txt" / f"{d.name}.md").exists():
            return "paper_data"

    # ② 1 层：legacy 但 paper 就是直接子目录（无 publisher 层）
    for d in dirs[:40]:
        if any(d.glob("main.md")):
            return "legacy"

    # ③ 2 层：legacy 标准布局 <publisher>/<paper_id>/main.md
    for d in dirs[:40]:
        subs = sorted(p for p in d.iterdir() if p.is_dir()) if d.is_dir() else []
        for sub in subs[:10]:
            if any(sub.glob("main.md")) or any(sub.glob("si*.md")):
                return "legacy"
        # 也可能 publisher 层下就是 txt 目录（混合布局）
        for sub in subs[:10]:
            if (sub / f"{sub.name}_content_list.json").exists():
                return "paper_data"

    return "unknown"


def _doi_variants(paper_id: str) -> str:
    """目录名里的 DOI 占位符还原：10.1002_adfm.x → 10.1002/adfm.x。"""
    return paper_id.replace("_", "/", 1)


def _year_from_id(paper_id: str) -> int | None:
    """从 DOI 里撬年份（10.1016_j.matt.2024.02.004 → 2024）。"""
    for m in re.finditer(r"(19|20)(\d{2})", paper_id):
        y = int(m.group(0))
        if 1990 <= y <= 2027:
            return y
    return None


# ── paper_data 布局 ───────────────────────────────────────

def _iter_paper_data_dirs(root: Path):
    for d in sorted(p for p in root.iterdir() if p.is_dir()):
        txt = d / "txt"
        md = txt / f"{d.name}.md"
        if md.exists():
            yield d, md


def discover_paper_data(root: Path, limit: int | None = None,
                        allowed: set[str] | None = None,
                        with_legacy_si: bool = True) -> list:
    """扫描 paper_data 布局：<paper_id>/txt/<paper_id>.md。

    正文取新语料；SI 从旧语料按 paper_id 精确回挂（新语料没转 SI）。
    """
    from .segment import Paper, _extract_title, _keyword_hits

    papers: list[Paper] = []
    skipped: list[str] = []

    for d, md in _iter_paper_data_dirs(root):
        pid = d.name
        if allowed is not None and pid not in allowed:
            skipped.append(pid)
            continue

        main_text = md.read_text(encoding="utf-8", errors="ignore")
        sis = legacy_si_for(pid) if with_legacy_si else []
        si_text = "".join(p.read_text(encoding="utf-8", errors="ignore") for p in sis)

        papers.append(
            Paper(
                paper_id=pid,
                doi=_doi_variants(pid),
                publisher=_publisher_from_doi(pid),
                year=_year_from_id(pid),
                title=_extract_title(main_text),
                main_path=str(md),
                si_paths=[str(p) for p in sis],
                n_main_chars=len(main_text),
                n_si_chars=len(si_text),
                has_main=True,
                sam_keyword_hits=_keyword_hits(main_text + si_text),
            )
        )
        if limit and len(papers) >= limit:
            return papers

    if allowed is not None:
        log.info("清单过滤：收 %d 篇，跳过清单外 %d 篇", len(papers), len(skipped))
    n_si = sum(1 for p in papers if p.si_paths)
    log.info("paper_data 布局：%d 篇正文，其中 %d 篇挂上了旧语料 SI",
             len(papers), n_si)
    return papers


def _publisher_from_doi(paper_id: str) -> str:
    """从 DOI 前缀粗判出版社。只用于统计，不影响抽取。"""
    low = paper_id.lower()
    table = (
        ("10.1002", "wiley"), ("10.1021", "acs"), ("10.1039", "rsc"),
        ("10.1016", "elsevier"), ("10.1126", "aaas"), ("10.1038", "nature"),
        ("10.1088", "iop"), ("10.1007", "springer"), ("10.1149", "ecs"),
        ("10.1016_j", "elsevier"), ("10.26599", "tsinghua"),
    )
    for prefix, name in table:
        if low.startswith(prefix):
            return name
    return "other"


# ── legacy 布局（保留原逻辑，供旧数据/回归用）────────────────

def discover_legacy(root: Path, limit: int | None = None,
                    allowed: set[str] | None = None) -> list:
    """扫描 legacy 布局：<publisher>/<paper_id>/{main,si*}.md。"""
    from .segment import (Paper, _extract_title, _extract_year,
                          _keyword_hits, _normalize_doi_from_dirname)

    papers: list[Paper] = []
    skipped: list[str] = []
    if not root.exists():
        return papers

    for pub_dir in sorted(p for p in root.iterdir() if p.is_dir()):
        for paper_dir in sorted(p for p in pub_dir.iterdir() if p.is_dir()):
            if allowed is not None and paper_dir.name not in allowed:
                if any(paper_dir.glob("main.md")) or any(paper_dir.glob("si*.md")):
                    skipped.append(paper_dir.name)
                continue
            mains = sorted(paper_dir.glob("main.md"))
            sis = sorted(paper_dir.glob("si*.md"))
            if not mains and not sis:
                continue
            main_path = mains[0] if mains else None
            main_text = (main_path.read_text(encoding="utf-8", errors="ignore")
                         if main_path else "")
            si_text = "".join(p.read_text(encoding="utf-8", errors="ignore")
                              for p in sis)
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


def discover_papers(root: Path | None = None, limit: int | None = None,
                    allowed: set[str] | None = None,
                    backend: str | None = None) -> list:
    """统一入口：按布局自动分派。

    root 省略时按 backend 选默认根：
      legacy     → LEGACY_MARKDOWN_ROOT（旧 markdown 语料）
      paper_data → CORPUS_ROOT（新 paper_data 语料）
      auto       → CORPUS_ROOT，再靠目录结构探测
    """
    backend = backend or config.CORPUS_BACKEND
    if backend == "legacy":
        root = root or config.LEGACY_MARKDOWN_ROOT
        return discover_legacy(root, limit=limit, allowed=allowed)
    if backend == "paper_data":
        root = root or config.CORPUS_ROOT
        return discover_paper_data(root, limit=limit, allowed=allowed)

    root = root or config.CORPUS_ROOT
    layout = detect_layout(root)
    if layout == "paper_data":
        return discover_paper_data(root, limit=limit, allowed=allowed)
    if layout == "legacy":
        return discover_legacy(root, limit=limit, allowed=allowed)

    log.warning("语料布局识别失败（根=%s）——既不是 paper_data 也不是 legacy。"
                "检查 SAMSX_CORPUS 环境变量。", root)
    return []


# ── 图片/图注入口（paper_data 独有）────────────────────────

def figures_dir_for(paper_id: str, root: Path | None = None) -> Path | None:
    """新语料的组图目录 figures/<paper_id>/（有 manifest 才算数）。"""
    root = root or config.CORPUS_ROOT
    d = root / "figures" / paper_id
    if (d / "manifest.json").exists():
        return d
    return None


def txt_dir_for(paper_id: str, root: Path | None = None) -> Path | None:
    """新语料的 txt 目录（含 content_list + captions）。"""
    root = root or config.CORPUS_ROOT
    d = root / paper_id / "txt"
    if (d / f"{paper_id}_content_list.json").exists():
        return d
    return None

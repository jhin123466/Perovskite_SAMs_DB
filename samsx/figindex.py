"""图索引：从新语料（paper_data）产出 `ChemicalFigure`，供 molfigure 复用匹配逻辑。

## 为什么要这一层

`molfigure.py` 的图来源是旧 markdown 里的 `<summary>chemical</summary>` 标签——
新语料（MinerU 2.6.6 本地版）**完全没有这个标签**，所以旧后端在新数据上恒返回 0 张。

新语料有两份更可靠的图来源：

| 来源 | 内容 | 覆盖 |
|---|---|---|
| `figures/<DOI>/manifest.json` | **重组后的完整组图**（一张 = 一个 Figure） | 202 篇 / 231 张（185 structure + 46 mixed） |
| `txt/<DOI>_content_list.json` + `captions.json` | MinerU 切的面板碎片 + 自研图注 | 434 篇 / 3259 块 / 2334 条图注精确关联 |

优先用组图：它是「人眼看到的完整 Figure」，不是被切碎的面板。
组图没有时才回落到 content_list。

## 类型标签映射

两套标签体系必须对齐，否则 `molfigure.link_figures_to_molecules`
的 `want_types=("good",)` 过滤会全空：

    组图 manifest.type      molfigure label
    structure          →    good       纯二维骨架结构式
    mixed              →    suspect    结构式是次要面板
    other              →    reject     明确不要
    unknown            →    suspect    判不了，保守降级

## neighbor_lines 的用途

`molfigure` 策略 2（adjacency）靠「图块前后 4 行里出现分子名」兜底匹配。
新语料没有行概念，用 content_list 里的**相邻文本条目**近似：取该 image
条目前后各 2 条 text 条目的文本（content_list 本身是阅读顺序排列的）。
"""

from __future__ import annotations

import json
import logging
from pathlib import Path

from . import config

log = logging.getLogger("samsx.figindex")

# 组图 manifest.type → molfigure 的三级标签
_TYPE_MAP = {
    "structure": ("good", "组图-纯结构式"),
    "mixed": ("suspect", "组图-结构式为次"),
    "other": ("reject", "组图-非结构图"),
    "unknown": ("suspect", "组图-类型未判"),
}


def figure_type_label(manifest_type: str | None, reason: str = "") -> tuple[str, str]:
    """manifest 的 type → (label, reason)，label 用于 want_types 过滤。"""
    label, base = _TYPE_MAP.get((manifest_type or "unknown").lower(),
                                ("suspect", "组图-未知类型"))
    return label, (f"{base}:{reason}" if reason else base)


def _make_fig(paper_id: str, abs_path: str, image_path: str, caption: str,
              label: str, reason: str, source: str,
              neighbor_lines: list[str] | None = None):
    """构造 molfigure.ChemicalFigure（延迟 import，避免循环依赖）。"""
    from .molfigure import ChemicalFigure

    p = Path(abs_path)
    return ChemicalFigure(
        paper_id=paper_id,
        source=source,
        image_path=image_path,
        abs_path=str(p),
        caption=caption,
        line_start=0,
        line_end=0,
        neighbor_lines=list(neighbor_lines or []),
        exists=p.exists(),
        pre_label=label,
        pre_reason=reason,
    )


# ── 来源 1：组图 manifest ─────────────────────────────────

def figures_from_manifest(paper_id: str, root: Path | None = None) -> list:
    """读 figures/<DOI>/manifest.json，只取 saved=true 的组图。"""
    root = root or config.CORPUS_ROOT
    fdir = root / "figures" / paper_id
    man = fdir / "manifest.json"
    if not man.exists():
        return []

    try:
        items = json.loads(man.read_text(encoding="utf-8"))
    except Exception as exc:  # noqa: BLE001
        log.warning("manifest 读取失败 %s: %s", paper_id, exc)
        return []

    out = []
    for x in items:
        if not isinstance(x, dict) or not x.get("saved"):
            continue
        fn = x.get("file") or ""
        if not fn:
            continue
        label, reason = figure_type_label(x.get("type"), x.get("reason", ""))
        out.append(_make_fig(
            paper_id=paper_id,
            abs_path=str(fdir / fn),
            image_path=f"figures/{paper_id}/{fn}",
            caption=str(x.get("caption") or ""),
            label=label,
            reason=reason,
            source="group",
        ))
    return out


# ── 来源 2：content_list + captions ───────────────────────

def _load_json(path: Path):
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except Exception:  # noqa: BLE001
        return None


def figures_from_content_list(paper_id: str, root: Path | None = None) -> list:
    """读 content_list.json 的 image 条目，图注按 img_path 精确关联。

    坑：captions.json 的 img_index 是「该页图的下标」，实测按它关联
    会有错位；而 captions 里带 `img_path` 字段的 2334 条**可以精确 join**，
    直接用它。没 img_path 的图注只能同页粗匹配，这里不用（宁缺勿错）。
    """
    root = root or config.CORPUS_ROOT
    txt = root / paper_id / "txt"
    cl_path = txt / f"{paper_id}_content_list.json"
    if not cl_path.exists():
        return []

    items = _load_json(cl_path)
    if not isinstance(items, list):
        return []

    caps = _load_json(txt / "captions.json") or []
    cap_by_path: dict[str, dict] = {}
    for c in caps:
        if isinstance(c, dict) and c.get("img_path"):
            cap_by_path[str(c["img_path"])] = c

    # 相邻文本：content_list 按阅读顺序排列，用前后各 2 条 text 当 neighbor
    text_idx = [i for i, x in enumerate(items)
                if isinstance(x, dict) and x.get("type") == "text" and x.get("text")]

    def _neighbors(pos: int) -> list[str]:
        near = [i for i in text_idx if abs(i - pos) <= 4 and i != pos]
        return [str(items[i].get("text", ""))[:400] for i in near[:4]]

    out = []
    for i, x in enumerate(items):
        if not isinstance(x, dict) or not x.get("img_path"):
            continue
        img_path = str(x["img_path"])
        abs_p = txt / img_path
        cap = cap_by_path.get(img_path) or {}
        caption = str(cap.get("text") or "")

        # 类型判定：优先用图注分类器（与组图同一套判据）
        from .contlist import classify_figure
        ctype, creason = classify_figure(caption)
        label = {"structure": "good", "mixed": "suspect",
                 "other": "reject", "unknown": "suspect"}.get(ctype, "suspect")

        out.append(_make_fig(
            paper_id=paper_id,
            abs_path=str(abs_p),
            image_path=img_path,
            caption=caption,
            label=label,
            reason=f"{ctype}:{creason}",
            source="content_list",
            neighbor_lines=_neighbors(i),
        ))
    return out


# ── 统一入口 ──────────────────────────────────────────────

def figures_for_paper(paper_id: str, root: Path | None = None,
                      prefer_groups: bool = True) -> list:
    """取一篇论文的图。优先组图，没有则回落 content_list 面板。"""
    root = root or config.CORPUS_ROOT

    if prefer_groups:
        figs = figures_from_manifest(paper_id, root)
        if figs:
            return figs

    return figures_from_content_list(paper_id, root)


def scan_all(paper_ids: list[str], root: Path | None = None,
             prefer_groups: bool = True) -> dict[str, list]:
    """批量取图：{paper_id: [ChemicalFigure, ...]}，只保留非空。"""
    out: dict[str, list] = {}
    for pid in paper_ids:
        figs = figures_for_paper(pid, root, prefer_groups=prefer_groups)
        if figs:
            out[pid] = figs
    return out

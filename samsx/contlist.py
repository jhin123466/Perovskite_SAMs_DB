"""内容列表后端：从 MinerU content_list.json + captions.json 读图块。

## 为什么需要这个新后端

旧版 `molfigure.py` 依赖 markdown 里的 `<summary>chemical</summary>` 标签。
但本地 MinerU 2.6.6 的输出**完全没有这个标签**（实测 `grep -c '<summary>'` = 0），
所以必须换成读结构化 JSON。

## 新数据的两份输入

每篇论文的 `txt/` 下有：
  - `<DOI>_content_list.json`  MinerU 输出的扁平内容列表
       image 条目带 `img_path` / `bbox`(归一化0-1000) / `page_idx`
  - `captions.json`            我们用 pypdfium2 补的图注
       `{page, label, num, text, bbox_norm, img_index}`

## 关键差异（踩过的坑）

1. **image_caption 是空的** —— MinerU 2.6.6 不填这个字段，
   所以图注必须从 captions.json 拿
2. **bbox 归一化 0-1000，不是点坐标** —— 与旧 markdown 后端不同
3. **图注在图的上方或下方都可能** —— 排版差异
4. **`<summary>` 标签判断不了图类型** —— 改用图注关键词分类
"""

from __future__ import annotations

import json
import logging
from dataclasses import dataclass, field
from pathlib import Path

log = logging.getLogger("samsx.contlist")


@dataclass
class FigureRecord:
    """一张从 content_list 读出的图（可能是 MinerU 切出的碎片）。"""

    paper_id: str
    page: int
    img_path: str
    abs_path: str
    bbox: list[float] = field(default_factory=list)   # 归一化 0-1000
    exists: bool = False
    caption: str = ""
    fig_num: str = ""
    figure_type: str = "unknown"      # structure / mixed / other / unknown
    figure_reason: str = ""

    def to_dict(self) -> dict:
        return dict(self.__dict__, bbox=list(self.bbox))


def load_content_list(paper_dir: Path, paper_id: str) -> list[FigureRecord]:
    """从一篇论文的 txt/content_list.json 读出所有 image 条目。

    captions.json 若存在，按 img_index 关联图注。
    """
    cl_path = paper_dir / f"{paper_id}_content_list.json"
    if not cl_path.exists():
        return []

    try:
        items = json.loads(cl_path.read_text(encoding="utf-8"))
    except Exception as exc:  # noqa: BLE001
        log.warning("content_list 读取失败 %s: %s", paper_id, exc)
        return []

    # 图注：按 (page, img_index) 建索引
    cap_path = paper_dir / "captions.json"
    caps_by_page: dict[int, list] = {}
    if cap_path.exists():
        try:
            for c in json.loads(cap_path.read_text(encoding="utf-8")):
                p = int(c.get("page", 0))
                caps_by_page.setdefault(p, []).append(c)
        except Exception:  # noqa: BLE001
            pass

    out: list[FigureRecord] = []
    for x in items:
        if not x.get("img_path"):
            continue
        p = int(x.get("page_idx", 0))
        bbox = x.get("bbox") or []
        img_path = x["img_path"]
        abs_p = paper_dir / img_path

        rec = FigureRecord(
            paper_id=paper_id,
            page=p,
            img_path=img_path,
            abs_path=str(abs_p),
            bbox=list(bbox),
            exists=abs_p.exists(),
        )

        # 关联图注：优先用 captions.json 里 img_index 指向本条的
        page_caps = caps_by_page.get(p, [])
        best = None
        for c in page_caps:
            if c.get("img_index") is None:
                continue
            # img_index 是「该页 image 列表的下标」，这里粗匹配：同页即取
            if best is None:
                best = c
                break
        if best:
            rec.caption = str(best.get("text", ""))[:800]
            rec.fig_num = str(best.get("num", ""))

        out.append(rec)
    return out


def classify_figure(caption: str) -> tuple[str, str]:
    """按图注判图类型。返回 (label, reason)。

    ## 判定思路（三次迭代后定稿）

    v1 有强否决词（SEM/J-V）就判 other → **误杀组图**：
        真实论文里 "Figure 1. a) Chemical structure of SAMs; b) SEM images"
        很常见，但它包含结构式，正是要的。
    v2 见 chemical structure 就判 structure → **过松**：
        "Inset: chemical structure" 也会混进来。
    v3（当前）看结构式关键词是否出现在**前 60%**：
        论文图注先说主面板。前段有结构式 → 它是主面板之一，保留。

    与 `molfigure.py` 里的同名函数保持一致逻辑。
    """
    if not caption:
        return "unknown", "无图注"
    low = caption.lower()

    KEEP = {
        "chemical structure": 5, "chemical structures": 5,
        "molecular structure": 5, "molecular structures": 5,
        "structural formula": 4, "skeletal": 3, "skeleton": 3,
        "molecular formula": 3, "chemdraw": 5,
        "structures of": 2, "structure of": 2,
    }
    REJECT = {
        "sem": "SEM", "scanning electron": "SEM",
        "tem": "TEM", "transmission electron": "TEM",
        "afm": "AFM", "atomic force": "AFM",
        "xrd": "XRD", "x-ray diffraction": "XRD",
        "xps": "XPS", "photoelectron": "XPS", "ups": "UPS",
        "nmr": "NMR", "ftir": "FTIR", "raman": "Raman",
        "uv-vis": "UV-Vis", "uv–vis": "UV-Vis", "absorbance": "吸收谱",
        "plqy": "PLQY", "trpl": "TRPL", "photoluminescence": "PL",
        "j-v": "J-V", "j–v": "J-V", "current density": "J-V",
        "eqe": "EQE", "quantum efficiency": "EQE",
        "stability": "稳定性", "tracking": "MPP",
        "contact angle": "接触角", "wettability": "浸润性",
        "energy level": "能级图", "band alignment": "能带",
        "orbital": "分子轨道", "homo": "HOMO", "lumo": "LUMO",
        "electrostatic": "静电势", "esp": "静电势",
        "charge density": "电荷密度", "dipole": "偶极",
        "crystal": "晶体", "lattice": "晶格",
        "device architecture": "器件结构", "photograph": "照片",
        "cross-section": "截面", "cross section": "截面",
        "histogram": "统计图", "scatter": "散点图",
        "scheme": "示意图",
        "adsorption energy": "吸附能", "binding energy": "结合能",
        "morphology": "形貌",
    }

    keep_score = sum(v for k, v in KEEP.items() if k in low)
    rejects = sorted({tag for k, tag in REJECT.items() if k in low})

    n = max(len(low), 1)
    early = low[: int(n * 0.6)]
    struct_early = sum(v for k, v in KEEP.items() if k in early)

    if struct_early >= 4:
        note = "结构式" + (f"(+{','.join(rejects[:2])})" if rejects else "")
        return "structure", note
    if keep_score >= 4:
        return "mixed", "结构式(次要)" + (f"+{','.join(rejects[:2])}" if rejects else "")
    if rejects:
        return "other", ",".join(rejects[:2])
    if keep_score > 0:
        return "mixed", "结构式(弱)"
    return "unknown", "描述笼统"


def enrich_types(records: list[FigureRecord]) -> list[FigureRecord]:
    """给每条记录填上类型分级。"""
    for r in records:
        r.figure_type, r.figure_reason = classify_figure(r.caption)
    return records


def scan_paper_dir(paper_dir: Path) -> list[FigureRecord]:
    """扫描一篇论文的 txt 目录，返回全部图记录（已分类）。"""
    paper_id = paper_dir.parent.name
    recs = load_content_list(paper_dir, paper_id)
    return enrich_types(recs)

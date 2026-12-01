"""路线 B：直接从 PDF 裁组图，绕开 MinerU 的黑盒切图。

问题背景
--------
MinerU 的 API 没有控制图片切分粒度的参数——它把 Figure 1 里的
(a)(b)(c) 三个面板、或者 4PACz/Me-4PACz/MeO-4PACz 三个并排分子，
切成三张独立小图。这样拼不回"组图"，找分子时反而更麻烦。

本模块用 PyMuPDF 直接读 PDF 的版面结构：
  1. page.get_text("dict") 拿到每个图块的 bbox（精确到点）
  2. 按版面规则把相邻图块合并成"组图区域"
  3. page.get_pixmap(clip=bbox) 按区域裁一张图

相比 MinerU 的优势
------------------
- 粒度可控：合并规则写在代码里，想粗就粗、想细就细
- 不花钱：纯本地，720 篇约 10-20 分钟
- 不动 md：markdown 一个字不改，chunk_id 不变，已抽取结果不废

关键设计：怎么判"同一个组图"
--------------------------
PDF 的版面里，一张 Figure 由若干 image block 组成（有的图是位图，
有的是矢量绘制）。判据用**垂直/水平间距阈值**：

  垂直间距 < v_gap  → 同一组（上下排列的多面板）
  水平间距 < h_gap  → 同一组（左右并排的分子结构）

然后对每个合并后的区域，向外扩展一个 margin 把轴标/图注数字包进来。

注意 caption 的处理：图注通常在图片**下方**，是 text block。
本模块默认把图注一起裁进来（可通过 include_caption 关闭），
因为图注里常写着分子名，对后续找分子有用。
"""

from __future__ import annotations

import logging
import re
from dataclasses import dataclass, field
from pathlib import Path

log = logging.getLogger("samsx.pdfcrop")

try:
    import fitz  # PyMuPDF
    FITZ_OK = True
except ImportError:
    FITZ_OK = False
    log.warning("PyMuPDF 不可用，PDF 裁图功能关闭")


# ═══════════════════════════════════════════════════════════
# 配置
# ═══════════════════════════════════════════════════════════

@dataclass
class CropConfig:
    """组图合并参数。

    默认值经过实测校准（见 test 脚本）：
      v_gap=25pt   上下相邻面板合并（A4 页高约 842pt，25pt 约 0.9cm）
      h_gap=35pt   左右并排分子合并（比纵向松，因为并排图常带轴标留白）
      margin=8pt   区域外扩，把坐标轴刻度和图注序号包进来
      min_size=80  小于这个边长的块丢弃（避免把单个字母/线条当图）
      include_caption=True  图注一起裁（图注里有分子名）
    """

    v_gap: float = 25.0
    h_gap: float = 35.0
    margin: float = 8.0
    min_size: float = 80.0
    include_caption: bool = True
    # 图注距图块多远还算是它的。
    #
    # ⚠️ 不能设太小（实测教训）：矢量化面板（(c)(d) 示意图、能级图）不会出现在
    # PyMuPDF 的 image block 里，于是"图片区域底部"会比视觉上的图底高很多。
    # 实测 acsnano.4c06396 第2页：位图只到 y=296，但 Figure 1 的 (c)(d) 是矢量
    # 画到 y≈430，图注在 y=440 —— 间距 144pt。设 30pt 会漏掉所有这类图注。
    #
    # 但也不能无限放宽，否则会把正文段落当成图注。所以配合
    # _assign_captions 里的"中间不能隔着正文"检查一起用。
    caption_gap: float = 160.0
    dpi: int = 200
    skip_pages: int = 0           # 跳过前 N 页（封面/版权）

    # ── 矢量图检测（补位图覆盖不到的矢量化面板）──
    #
    # ⚠️ 性能提示：开启后，矢量密集的页面会显著变慢。
    #    实测 acsnano.4c06396 第 2 页有 1,200,452 个绘图元素，
    #    page.get_drawings() 本身要 ~25 秒（这是 PyMuPDF 的固有开销，
    #    抽样发生在这之后，救不了）。
    #    720 篇全量预估：多数页 <1 秒，但矢量密集的页会拖慢整体。
    #    如果要快速跑一遍先看覆盖率，可以关掉（vector_enable=False），
    #    代价是纯矢量面板（ChemDraw 路径画的分子式、能级图）会被漏掉。
    vector_enable: bool = True
    vector_cell: float = 60.0          # 聚类网格大小（pt）
    vector_min_elements: int = 30      # 一个簇至少多少绘图元素才算图
    vector_min_density: float = 0.02   # 元素数/pt²，低于此视为表格框线
    vector_skip_if_many: int = 300000  # 绘图元素超过此数则跳过（太慢，多为整页矢量底纹）


@dataclass
class CropResult:
    """一张裁出来的组图。"""

    paper_id: str
    page: int                     # 1-based
    index: int                    # 该页第几张
    out_path: str
    bbox: list[float] = field(default_factory=list)
    n_blocks: int = 0             # 由几个 image block 合并而来
    caption: str = ""
    width: int = 0
    height: int = 0
    bytes: int = 0

    def to_dict(self) -> dict:
        return dict(self.__dict__, bbox=list(self.bbox))


# ═══════════════════════════════════════════════════════════
# 版面分析
# ═══════════════════════════════════════════════════════════

def _bbox_union(a, b) -> tuple[float, float, float, float]:
    return (min(a[0], b[0]), min(a[1], b[1]), max(a[2], b[2]), max(a[3], b[3]))


def _v_gap(a, b) -> float:
    """两个 bbox 之间的垂直间距。重叠则为负。"""
    if a[3] < b[1]:
        return b[1] - a[3]
    if b[3] < a[1]:
        return a[1] - b[3]
    return -1.0


def _h_gap(a, b) -> float:
    """两个 bbox 之间的水平间距。重叠则为负。"""
    if a[2] < b[0]:
        return b[0] - a[2]
    if b[2] < a[0]:
        return a[0] - b[2]
    return -1.0


def _should_merge(a, b, cfg: CropConfig,
                  caption_bboxes: list | None = None) -> bool:
    """判断两个图块是否属于同一组图。

    两种合并模式：
      纵向：垂直间距 < v_gap 且水平方向有重叠（上下排列的多面板）
      横向：水平间距 < h_gap 且垂直方向有重叠（左右并排的分子）

    为什么要"另一个方向有重叠"这个条件：
      同一页上，左栏的图 1 和右栏的图 2 可能垂直间距很小，
      但它们分属两个不同的 figure，不该合并。
      加上"水平有重叠"就排除了这种跨栏误合。

    ⚠️ caption_bboxes 是第二道闸门（实测发现必须加）：
      只有间距判据时，Figure 2 和紧挨着的 Figure 3 会被并成一张
      （实测 acsnano.4c06396 第4页把两个 figure 合并成 1446x1106 的大图）。
      图注是天然的 figure 边界——两个图块之间如果**隔着一条图注**，
      就一定属于不同 figure，不管间距多小。
    """
    vg = _v_gap(a, b)
    hg = _h_gap(a, b)

    # 图注分隔闸门：两块的垂直区间之间若存在图注，判为不同组
    if caption_bboxes:
        lo, hi = (a[3], b[1]) if a[3] < b[1] else (b[3], a[1])
        if hi > lo:                      # 有纵向间隙才可能隔着东西
            for cb in caption_bboxes:
                # 图注的顶边落在两块的间隙里 → 它是分界
                if lo - 2 <= cb[1] <= hi + 2:
                    # 水平方向也要跟两块都有关联，避免把别栏的图注当分界
                    if (min(cb[2], a[2]) > max(cb[0], a[0])
                            or min(cb[2], b[2]) > max(cb[0], b[0])):
                        return False

    # 纵向相邻：垂直间距小，且水平投影有重叠
    if 0 <= vg <= cfg.v_gap:
        overlap = min(a[2], b[2]) - max(a[0], b[0])
        if overlap > 0:
            return True

    # 横向相邻：水平间距小，且垂直投影有重叠
    if 0 <= hg <= cfg.h_gap:
        overlap = min(a[3], b[3]) - max(a[1], b[1])
        if overlap > 0:
            return True

    return False


def _collect_vector_blocks(page, cfg: CropConfig) -> list[tuple]:
    """把矢量绘图聚成"图块"，补上位图 bbox 覆盖不到的区域。

    为什么需要这一步（实测教训）：
      PyMuPDF 的 image block 只报**位图**。矢量化面板（能级图、示意图、
      ChemDraw 直接用路径画的分子式）完全不出现在 blocks 里。
      后果：acsnano.4c06396 第 2 页的 Figure 1，(c)(d) 是矢量，
      位图只到 y=296，而实际图内容画到 y≈430，裁剪框就漏掉了下半部分。

    难点：一页可能有上百万个绘图元素（实测 acsnano p2 有 1,200,452 个），
    逐个当块会炸。所以先按元素密度做网格聚类，只保留"看起来像图"的簇：
      - 元素数 > min_elements（正文表格线/页眉分隔线很少）
      - 簇的 bbox 面积足够大
      - 密度足够高（稀疏的线条是表格框线，不是图）
    """
    try:
        draws = page.get_drawings()
    except Exception:  # noqa: BLE001
        return []
    if not draws:
        return []

    # 超密集页面直接放弃矢量检测：
    # 几十万个绘图元素的多半是整页矢量底纹/渐变，不是有意义的图表，
    # 而 get_drawings() 的开销已经付掉了，再聚类只是雪上加霜。
    if len(draws) > cfg.vector_skip_if_many:
        log.debug("矢量元素过多(%d)，跳过矢量检测", len(draws))
        return []

    # 性能闸门：一页绘图元素超过上限时只做抽样，不做逐元素处理。
    #
    # 实测：acsnano.4c06396 第 2 页有 1,200,452 个绘图元素（整页矢量图），
    # 逐个算 bbox 要 30 秒。但对"找图的区域"这个目的来说，抽样 1/20 的
    # 元素就够了——密集的矢量图，抽哪部分都能框出同一个区域。
    # 稀疏的情况本来就不该被判为图（会被 vector_min_elements 挡掉）。
    MAX_ELEMENTS = 20000
    n_raw = len(draws)
    sample_factor = 1.0
    if n_raw > MAX_ELEMENTS:
        step = max(1, n_raw // MAX_ELEMENTS)
        sample_factor = step          # 抽样后元素数 ≈ 原始的 1/step
        draws = draws[::step]

    # 只取有 rect 的，且忽略退化成线/点的元素（表格框线、页眉分隔线）
    pts: list[tuple[float, float]] = []
    for dr in draws:
        r = dr.get("rect")
        if not r:
            continue
        w, h = r[2] - r[0], r[3] - r[1]
        if w < 3 and h < 3:
            continue                      # 点/短线段
        if (w < 3 and h > 20) or (h < 3 and w > 20):
            continue                      # 直框线
        # 用元素中心参与聚类
        pts.append(((r[0] + r[2]) / 2, (r[1] + r[3]) / 2, r[0], r[1], r[2], r[3]))

    if len(pts) < cfg.vector_min_elements:
        return []

    # 网格聚类：把页面切成 cell 大小的格子，相邻有元素的格子合并
    cell = cfg.vector_cell
    grid: dict[tuple[int, int], list] = {}
    for p in pts:
        gx, gy = int(p[0] // cell), int(p[1] // cell)
        grid.setdefault((gx, gy), []).append(p)

    # 并查集合并相邻格子
    keys = list(grid.keys())
    idx = {k: i for i, k in enumerate(keys)}
    parent = list(range(len(keys)))

    def find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a: int, b: int) -> None:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb

    for (gx, gy) in keys:
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                nk = (gx + dx, gy + dy)
                if nk in idx:
                    union(idx[(gx, gy)], idx[nk])

    groups: dict[int, list] = {}
    for k in keys:
        groups.setdefault(find(idx[k]), []).append(k)

    out: list[tuple] = []
    for cells in groups.values():
        pts_g = [p for k in cells for p in grid[k]]
        # 抽样后元素数要还原成原始量级再比阈值，否则密集图会被误杀
        est_elements = len(pts_g) * sample_factor
        if est_elements < cfg.vector_min_elements:
            continue
        x0 = min(p[2] for p in pts_g)
        y0 = min(p[3] for p in pts_g)
        x1 = max(p[4] for p in pts_g)
        y1 = max(p[5] for p in pts_g)
        w, h = x1 - x0, y1 - y0
        if w < cfg.min_size or h < cfg.min_size:
            continue
        # 密度检查（同样用还原后的元素数）：元素数 / 面积（pt²）
        density = est_elements / max(w * h, 1)
        if density < cfg.vector_min_density:
            continue
        out.append((x0, y0, x1, y1))
    return out


def _collect_caption_bboxes(page) -> list[tuple[float, float, float, float]]:
    """收集本页所有图注文本框的 bbox，用于当合并分界线。"""
    out = []
    for b in page.get_text("dict")["blocks"]:
        if b.get("type") != 0:
            continue
        bb = b.get("bbox")
        if not bb:
            continue
        txt = ""
        for line in b.get("lines", []):
            for span in line.get("spans", []):
                txt += span.get("text", "")
            txt += " "
        txt = re.sub(r"\s+", " ", txt).strip()
        if _CAPTION_RE.match(txt):
            out.append(tuple(bb))
    return out


def _cluster_blocks(blocks: list[tuple[float, float, float, float]],
                    cfg: CropConfig,
                    caption_bboxes: list | None = None) -> list[list[int]]:
    """把图块按相邻关系聚成组。返回 [[块下标...], ...]。

    用并查集：任意两块之间若满足合并条件就 union。
    这样能处理"三个并排分子 + 下面一行轴标"这种复杂布局。
    """
    n = len(blocks)
    parent = list(range(n))

    def find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(x: int, y: int) -> None:
        px, py = find(x), find(y)
        if px != py:
            parent[px] = py

    for i in range(n):
        for j in range(i + 1, n):
            if _should_merge(blocks[i], blocks[j], cfg, caption_bboxes):
                union(i, j)

    groups: dict[int, list[int]] = {}
    for i in range(n):
        groups.setdefault(find(i), []).append(i)
    return list(groups.values())


_CAPTION_RE = re.compile(r"^\s*(?:Figure|Fig\.?|Scheme|Table)\s*S?(\d+)", re.I)


def _body_blocks_between(page, region: tuple, cap_bbox: tuple) -> int:
    """数一数图区域与候选图注之间夹了多少**正文**文本块。

    为什么需要这个：caption_gap 放宽到 160pt 是为了跨过矢量面板占的空白，
    但这样也可能把下方的正文段落拉进来当图注。正文段落的特征：
      - 不以 Figure/Fig./Table 开头
      - 行数多、字数多
    只要中间夹着正文块，就判定这条图注不属于这个区域。
    """
    n = 0
    gap_lo, gap_hi = region[3], cap_bbox[1]
    if gap_hi <= gap_lo:
        return 0
    for b in page.get_text("dict")["blocks"]:
        if b.get("type") != 0:
            continue
        bb = b.get("bbox")
        if not bb:
            continue
        # 块的中心落在间隙里
        cy = (bb[1] + bb[3]) / 2
        if not (gap_lo < cy < gap_hi):
            continue
        txt = _block_text(b)
        if not txt:
            continue
        if _CAPTION_RE.match(txt):
            continue          # 图注本身不算正文
        if len(txt) > 40:     # 长文本 = 正文段落
            n += 1
    return n


def _find_caption(page, region: tuple[float, float, float, float],
                  cfg: CropConfig) -> tuple[str, tuple[float, float, float, float] | None]:
    """在区域下方找图注，返回 (文本, 图注 bbox)。

    图注特征：以 Figure/Fig./Scheme/Table + 数字开头。
    位置：紧贴区域下方（间距 < caption_gap），且水平方向跟区域有实质重叠。

    ⚠️ 一个页面只能有一张图对应一条图注：本函数只返回最近的候选，
    由调用方保证一页多图时按位置就近分配（见 _assign_captions）。
    """
    text_blocks = [
        b for b in page.get_text("dict")["blocks"]
        if b.get("type") == 0
    ]
    best = None
    for b in text_blocks:
        bb = b["bbox"]
        if bb[1] < region[3] - 5:      # 必须在区域下方
            continue
        gap = bb[1] - region[3]
        if gap > cfg.caption_gap:
            continue
        txt = _block_text(b)
        if not _CAPTION_RE.match(txt):
            continue
        # 图与图注之间不能夹正文（否则是正文段落，不是图注）
        if _body_blocks_between(page, region, tuple(bb)) > 2:
            continue
        # 水平方向要有实质重叠（超过较窄一方宽度的 50%），
        # 避免把别栏的图注算进来
        overlap = min(bb[2], region[2]) - max(bb[0], region[0])
        narrower = min(bb[2] - bb[0], region[2] - region[0])
        if narrower <= 0 or overlap < narrower * 0.5:
            continue
        if best is None or gap < best[0]:
            best = (gap, txt, bb)

    if best:
        return best[1], best[2]
    return "", None


def _block_text(b) -> str:
    txt = ""
    for line in b.get("lines", []):
        for span in line.get("spans", []):
            txt += span.get("text", "")
        txt += " "
    return re.sub(r"\s+", " ", txt).strip()


def _assign_captions(page, regions: list[tuple], cfg: CropConfig) -> list[str]:
    """一页多图时，把图注按位置就近分给各区域。

    为什么需要单独分配：原来的做法是每个区域各自向下找图注，
    结果同一张图注会被两个区域都认领（因为都在它上方）——实测发现
    Figure 2 和 Figure 3 因此被错标成同一个 caption。
    这里改成：先收集全部图注，再按"哪个区域离它最近且水平重叠"分配，
    每条图注只给一个区域。
    """
    caps = []
    for b in page.get_text("dict")["blocks"]:
        if b.get("type") != 0:
            continue
        bb = b.get("bbox")
        if not bb:
            continue
        txt = _block_text(b)
        if _CAPTION_RE.match(txt):
            caps.append({"bbox": tuple(bb), "text": txt, "used": False})

    assigned = [""] * len(regions)
    # 每个区域找最近的未用图注
    for ri, region in enumerate(regions):
        best = None
        for c in caps:
            if c["used"]:
                continue
            bb = c["bbox"]
            if bb[1] < region[3] - 5:
                continue
            gap = bb[1] - region[3]
            if gap > cfg.caption_gap:
                continue
            overlap = min(bb[2], region[2]) - max(bb[0], region[0])
            narrower = min(bb[2] - bb[0], region[2] - region[0])
            if narrower <= 0 or overlap < narrower * 0.5:
                continue
            # 图与图注之间不能夹正文
            if _body_blocks_between(page, region, bb) > 2:
                continue
            if best is None or gap < best[0]:
                best = (gap, c)
        if best:
            best[1]["used"] = True
            assigned[ri] = best[1]["text"]
    return assigned


# ═══════════════════════════════════════════════════════════
# 主流程
# ═══════════════════════════════════════════════════════════

def crop_pdf_figures(
    pdf_path: Path,
    paper_id: str,
    out_dir: Path,
    cfg: CropConfig | None = None,
    *,
    max_pages: int | None = None,
) -> list[CropResult]:
    """从一篇 PDF 裁出所有组图。

    返回 CropResult 列表；每张图的文件写到 out_dir。
    """
    cfg = cfg or CropConfig()
    if not FITZ_OK:
        return []
    if not pdf_path.exists():
        log.warning("PDF 不存在: %s", pdf_path)
        return []

    out_dir.mkdir(parents=True, exist_ok=True)
    results: list[CropResult] = []

    try:
        doc = fitz.open(pdf_path)
    except Exception as exc:  # noqa: BLE001
        log.warning("打开失败 %s: %s", pdf_path, exc)
        return []

    try:
        n_pages = doc.page_count
        start = cfg.skip_pages
        end = n_pages if max_pages is None else min(n_pages, start + max_pages)

        for pno in range(start, end):
            page = doc[pno]
            try:
                d = page.get_text("dict")
            except Exception:  # noqa: BLE001
                continue

            # 收集候选图块：type==1 是位图
            blocks = []
            for b in d["blocks"]:
                bb = b.get("bbox")
                if not bb:
                    continue
                w, h = bb[2] - bb[0], bb[3] - bb[1]
                if w < cfg.min_size or h < cfg.min_size:
                    continue
                if b.get("type") == 1:
                    blocks.append(tuple(bb))

            # 补上矢量化面板：位图 blocks 覆盖不到它们
            if cfg.vector_enable:
                try:
                    vblocks = _collect_vector_blocks(page, cfg)
                except Exception:  # noqa: BLE001
                    vblocks = []
                for vb in vblocks:
                    # 已经被某个位图覆盖的矢量区域不重复加
                    covered = any(
                        vb[0] >= bk[0] - 10 and vb[2] <= bk[2] + 10
                        and vb[1] >= bk[1] - 10 and vb[3] <= bk[3] + 10
                        for bk in blocks
                    )
                    if not covered:
                        blocks.append(vb)

            if not blocks:
                continue

            # 本页图注 bbox，作为合并的分界线
            cap_bboxes = _collect_caption_bboxes(page)
            groups = _cluster_blocks(blocks, cfg, cap_bboxes)

            # 先把每组合并成区域（不急着裁），统一分配图注后再切
            regions: list[tuple] = []
            for grp in groups:
                region = blocks[grp[0]]
                for k in grp[1:]:
                    region = _bbox_union(region, blocks[k])
                rw, rh = region[2] - region[0], region[3] - region[1]
                if rw < cfg.min_size or rh < cfg.min_size:
                    continue
                regions.append((region, grp))

            if not regions:
                continue

            # 一页多图时统一分配图注（每条图注只给一个区域）
            captions = (
                _assign_captions(page, [r[0] for r in regions], cfg)
                if cfg.include_caption else [""] * len(regions)
            )

            idx = 0
            for (region, grp), caption in zip(regions, captions):
                clip_rect = region
                # 图注 bbox 并入裁剪区域（若该图注属于本区域）
                if caption and cfg.include_caption:
                    _c, cb = _find_caption(page, region, cfg)
                    if cb is not None:
                        clip_rect = _bbox_union(region, cb)

                # 外扩 margin，并夹到页面范围内
                clip = fitz.Rect(
                    max(page.rect.x0, clip_rect[0] - cfg.margin),
                    max(page.rect.y0, clip_rect[1] - cfg.margin),
                    min(page.rect.x1, clip_rect[2] + cfg.margin),
                    min(page.rect.y1, clip_rect[3] + cfg.margin),
                )
                if clip.width < cfg.min_size or clip.height < cfg.min_size:
                    continue

                out_path = out_dir / f"{paper_id}_p{pno+1:03d}_{idx:02d}.png"
                try:
                    pix = page.get_pixmap(clip=clip, dpi=cfg.dpi)
                    pix.save(str(out_path))
                except Exception as exc:  # noqa: BLE001
                    log.debug("裁图失败 p%d: %s", pno + 1, exc)
                    continue

                results.append(CropResult(
                    paper_id=paper_id,
                    page=pno + 1,
                    index=idx,
                    out_path=str(out_path),
                    bbox=[round(x, 1) for x in clip],
                    n_blocks=len(grp),
                    caption=caption[:400],
                    width=pix.width,
                    height=pix.height,
                    bytes=out_path.stat().st_size if out_path.exists() else 0,
                ))
                idx += 1
    finally:
        doc.close()

    return results


def crop_corpus(
    pdf_root: Path,
    out_root: Path,
    *,
    cfg: CropConfig | None = None,
    limit: int | None = None,
    only: str | None = None,
    max_pages: int | None = None,
) -> tuple[list[CropResult], dict]:
    """批量裁图。

    only: 只处理 paper_id 含该子串的（调试用）
    """
    cfg = cfg or CropConfig()
    all_results: list[CropResult] = []
    stats = {"n_pdfs": 0, "n_ok": 0, "n_figs": 0, "n_bytes": 0, "errors": []}

    pdfs = sorted(pdf_root.rglob("*.pdf"))
    if only:
        pdfs = [p for p in pdfs if only in p.stem]
    if limit:
        pdfs = pdfs[:limit]

    for pdf in pdfs:
        stats["n_pdfs"] += 1
        paper_id = pdf.stem
        paper_out = out_root / paper_id
        try:
            res = crop_pdf_figures(pdf, paper_id, paper_out, cfg,
                                   max_pages=max_pages)
        except Exception as exc:  # noqa: BLE001
            stats["errors"].append(f"{paper_id}: {exc}")
            continue
        if res:
            stats["n_ok"] += 1
            stats["n_figs"] += len(res)
            stats["n_bytes"] += sum(r.bytes for r in res)
            all_results.extend(res)
        log.info("%s → %d 张组图", paper_id[:40], len(res))

    return all_results, stats

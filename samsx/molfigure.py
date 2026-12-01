"""分子结构图索引：把「分子名」连到论文里的「结构图文件」。

为什么需要这一层：
补 SMILES 的最大瓶颈是——论文正文只写分子名，结构画在图里。
MinerU 转换时已经做了两件有价值的事：
  1. 把结构图裁出来存成 images/*.jpg
  2. 给每个图块打了 `<summary>chemical</summary>` 标签，并附一句文本描述
     （如 "Molecular structure of Me-4PACz, showing a fused ring system..."）

所以不需要从头做版面分析，只需把这三样东西对上：
    分子名（L2） ←→ chemical 图块描述 ←→ 图片文件路径

三种索引策略（从强到弱）：
  1. caption_match  —— 图块描述里直接出现分子名，最可靠
  2. adjacency      —— 图块前后 N 行的图片引用，位置相邻
  3. paper_fallback —— 该论文只有唯一分子时，全部 chemical 图都算候选（低置信）

产物：
    L1_mol_figures.jsonl   分子名 → 图片路径 + 匹配方式 + 置信度
    figures/<paper>/<name>_<hash>.jpg   可选：导出裁剪后的图片

为什么不做图像识别（OCR → SMILES）：
那是 MolScribe / MolParser 的活，属于下游。本层只负责「找到图」，
让补 SMILES 的人/AI 有明确的输入文件，不必翻 60 页 PDF。
"""

from __future__ import annotations

import logging
import re
from dataclasses import dataclass, field
from pathlib import Path

from .reconcile import MergedMolecule, normalize_name

log = logging.getLogger("samsx.molfigure")


# ═══════════════════════════════════════════════════════════
# MinerU chemical 块解析
# ═══════════════════════════════════════════════════════════

_DETAILS_BLOCK = re.compile(
    r"<details>\s*<summary>chemical</summary>(.*?)</details>", re.S | re.I
)
_IMG_REF = re.compile(r"!\[[^\]]*\]\(([^)]+\.(?:jpg|jpeg|png|tiff|gif))\)", re.I)


@dataclass
class ChemicalFigure:
    """一张化学结构图及其上下文。"""

    paper_id: str
    source: str                    # main / si1 / group / content_list
    image_path: str                # 相对 markdown 目录的路径，如 images/xxx.jpg
    abs_path: str                  # 绝对路径（若存在）
    caption: str                   # MinerU 给的结构描述
    line_start: int                # 图块起始行（1-based）
    line_end: int
    neighbor_lines: list[str] = field(default_factory=list)   # 前后文，用于找分子名
    exists: bool = False
    # 上游已判好的类型（新语料的组图 manifest 里带 type/reason）。
    # 非空时 `_classify` 直接采信，不再用 caption 二次判——因为组图是
    # 多面板合并的，单看 caption 判不出「主面板是不是结构式」，
    # 而 manifest 是分类阶段按「关键词在前 60%」判过的，更准。
    pre_label: str = ""            # good / suspect / reject
    pre_reason: str = ""

    def to_dict(self) -> dict:
        return dict(self.__dict__, neighbor_lines=list(self.neighbor_lines))


def _read_lines(path: Path) -> list[str]:
    return path.read_text(encoding="utf-8", errors="ignore").splitlines()


def extract_chemical_figures(
    paper_id: str,
    md_path: Path,
    *,
    neighbor: int = 4,
) -> list[ChemicalFigure]:
    """从一篇 markdown 里提取全部 chemical 图块。

    关键点：MinerU 的输出里 `<details><summary>chemical</summary>` 和实际的
    `![](images/xxx.jpg)` 是**相邻但不重叠**的两段。所以图块本身要记录描述文本，
    同时把前后 neighbor 行收集起来，那里才有图片路径和可能的分子名。
    """
    if not md_path.exists():
        return []

    lines = _read_lines(md_path)
    text = "\n".join(lines)
    md_dir = md_path.parent
    # 行号偏移表
    offsets: list[int] = []
    pos = 0
    for ln in lines:
        offsets.append(pos)
        pos += len(ln) + 1

    def line_of(char_idx: int) -> int:
        lo, hi = 0, len(offsets) - 1
        while lo < hi:
            mid = (lo + hi + 1) // 2
            if offsets[mid] <= char_idx:
                lo = mid
            else:
                hi = mid - 1
        return lo + 1

    out: list[ChemicalFigure] = []
    for m in _DETAILS_BLOCK.finditer(text):
        caption = re.sub(r"\s+", " ", m.group(1)).strip()
        start_line = line_of(m.start())
        end_line = line_of(m.end())

        lo = max(0, start_line - 1 - neighbor)
        hi = min(len(lines), end_line + neighbor)
        ctx = lines[lo:hi]

        # 就近的图片引用。
        #
        # 实测 MinerU 的实际排布（adfm.202600042）：
        #   66 <details>
        #   67 <summary>chemical</summary>
        #   69 <描述文本>
        #   70 </details>
        #   72 ![](images/xxx.jpg)      ← 图片在 details 之后 2 行
        #
        # 所以：先在图块**之后**找最近的图片；找不到再往前找（少数论文顺序相反）。
        img_ref = None
        after_seg = "\n".join(lines[end_line:hi])       # end_line 已是 0-based 下一行
        before_seg = "\n".join(lines[lo:max(lo, start_line - 1)])
        m_after = _IMG_REF.search(after_seg)
        if m_after:
            img_ref = m_after.group(1)
        else:
            all_before = list(_IMG_REF.finditer(before_seg))
            if all_before:
                img_ref = all_before[-1].group(1)

        out.append(
            ChemicalFigure(
                paper_id=paper_id,
                source=md_path.stem,
                image_path=img_ref or "",
                abs_path=str(md_dir / img_ref) if img_ref else "",
                caption=caption,
                line_start=start_line,
                line_end=end_line,
                neighbor_lines=ctx,
                exists=bool(img_ref and (md_dir / img_ref).exists()),
            )
        )
    return out


# ═══════════════════════════════════════════════════════════
# 分子名 → 结构图 匹配
# ═══════════════════════════════════════════════════════════

@dataclass
class FigureLink:
    """一条「分子 → 图片」的匹配结果。"""

    molecule_key: str | None
    molecule_name: str | None
    molecule_name_raw: str | None
    paper_id: str
    image_path: str          # 相对路径，如 images/xxx.jpg
    abs_path: str            # 绝对路径，导出时用
    image_exists: bool
    caption: str
    method: str            # caption_match | adjacency | paper_fallback | none
    confidence: float
    # 图类型分级：good = 纯二维骨架结构式；suspect = 带标注；reject = 明确不要
    figure_type: str = "suspect"
    figure_reason: str = ""
    # multi = 多分子并排（宽高比 > 2.2）。内容仍是二维结构式，但一张图里
    # 有 N 个分子；补 SMILES 时需要用检测器切开，不能整张丢给单分子 OCSR。
    layout: str = "single"        # single | multi | unknown
    image_features: dict = field(default_factory=dict)
    notes: list[str] = field(default_factory=list)

    def to_dict(self) -> dict:
        return dict(self.__dict__, notes=list(self.notes),
                    image_features=dict(self.image_features))


# 化学名专用常量
_HYPHENS = ("-", "\u2010", "\u2011", "\u2013", "\u2014", "\u00ad")

# 常见取代基前缀。名字前面挂这些说明只是母体，不是完整分子名。
_SUBSTITUENT_PREFIX = {
    "me", "meo", "et", "etO", "eto", "ph", "br", "cl", "f", "i", "cf3",
    "ome", "oh", "nh2", "cn", "tbu", "ibu", "pr", "bu", "hz", "tp",
    "2f", "3f", "4f", "5f",
}


def _name_pattern(name: str) -> re.Pattern | None:
    """把化学名编成「允许连字符插入」的正则。

    为什么不用 str.find：
      "4PACz" 和 "4-PACz" 是同一分子的两种写法，但 find("4pacz") 在
      "4-pacz" 里根本找不到——连字符插在中间就断了。
      所以把名字先去连字符，再在每个字符之间允许可选连字符。

      "Me-4PACz" → "me4pacz" → m-?e-?4-?p-?a-?c-?z
      这样 "me-4pacz" / "Me4PACz" / "ME-4-PACz" 都能匹配上。
    """
    squashed = re.sub(r"[\-_\.\s]+", "", str(name)).lower()
    if len(squashed) < 3:
        return None
    body = "-?".join(re.escape(c) for c in squashed)
    return re.compile(body, re.I)


def _is_standalone(lower_text: str, start: int, end: int) -> bool:
    """匹配段是不是「独立的一个化学名」，而不是更长分子名的一部分。

    判据：向前回溯，若紧邻连字符且连字符前面还有字母数字，
          说明这是某个更长名字的后缀（Me-4PACz 里的 4PACz）→ 不算独立。

    例（lower_text 上）：
        "structures of 4pacz and"  匹配 "4pacz" → 前是空格 → 独立 ✓
        "me-4pacz"                 匹配 "4pacz" → 前是 '-' 且再前是 'e' → 否 ✓
        "4-pacz"                   匹配 "4-pacz" → 前是空格 → 独立 ✓
        "me-4pacz"                 匹配 "pacz"  → 前是 '-' 且再前是 '4' → 否 ✓

    已知取舍：对**母体名**（如 "PACz" 作为 "4-PACz" 的一部分）判得偏保守——
    当连字符左边是数字时也判否。理由是库里的分子名基本都带取代位
    （2PACz / 4PACz / Me-4PACz），裸母体名单独成条的极少；
    宁可漏配，也不能让 "PACz" 把 "Me-4PACz" 的图抢走。
    """
    if start > 0:
        left = lower_text[start - 1]
        if left.isalpha():
            return False
        # 连字符前面是字母数字 → 是更长名字的后缀
        # （含 "4-PACz" 里 PACz 前面是数字这种保守判否）
        if left in _HYPHENS and start >= 2 and lower_text[start - 2].isalnum():
            return False
    if end < len(lower_text):
        right = lower_text[end]
        if right.isalpha():
            return False
    return True


def _name_in_text(name: str, text: str) -> bool:
    """名字是否是文本里的一个独立化学名（而非更长分子名的片段）。

    这个函数踩过的坑，每条都由真实数据暴露：

    坑 1  用 normalize_name 后的串做边界判断：normalize 删掉所有空格，
          "compound V1036 with" → "compoundv1036with"，"v1036" 左边是 'd'，
          判失配。→ 在**原始文本**上匹配。

    坑 2  纯子串匹配让 "2PACz" 命中 "Me-4PACz"。→ 加边界判断。

    坑 3  str.find 认不出连字符写法差异："4PACz" 找不到 "4-PACz"。→ 用正则。

    坑 4  光判"左边不是字母"不够："4PACz" 在 "Me-4PACz" 里左边是连字符，
          会被放行——但那是不同分子。→ 连字符要回溯判断。
    """
    if not name or not text:
        return False
    pat = _name_pattern(name)
    if pat is None:
        return False

    lower_text = text.lower()
    for m in pat.finditer(lower_text):
        if _is_standalone(lower_text, m.start(), m.end()):
            return True
    return False
    """名字是否精确出现在文本里（化学名专用边界规则）。

    这个函数踩过三个坑，每条都是真实数据暴露的：

    坑 1：**不能拿归一化串做边界判断**。`normalize_name` 会删掉所有空格，
          "compound V1036 with" 归一化成 "compoundv1036with"，此时 "v1036"
          左边是字母 'd'，任何"两侧不能是字母"的规则都判失配。
          正确：在原始文本上做大小写不敏感匹配。

    坑 2：纯子串匹配会让 "2PACz" 命中 "Me-4PACz"。

    坑 3：**光判"左边不是字母"不够**。"4PACz" 在 "Me-4PACz" 里左边是连字符，
          按坑 2 的规则会被放行——但 4PACz 和 Me-4PACz 是完全不同的分子。
          所以在连字符左侧还要再看一个字符、再跳过一个**取代基前缀字块**。

    化学命名法里，分子名常写成 `取代基-母体`（Me-4PACz / MeO-2PACz / Br-3PABCB）。
    所以匹配 `X` 时，如果 `X` 前面是 `-` 或 `‐`，要检查那个连字符左边是否还有
    一个"取代基词块"；有的话说明 `X` 只是母体，不是完整名字。
    例外：`4-PACz` 和 `4PACz` 是同一分子的两种写法——此时连字符左边是**数字**，
    数字不是取代基，应该放行。
    """
    if not name or not text:
        return False
    raw = str(name).strip()
    if len(raw) < 3:
        return False

    lower_text = text.lower()
    lower_name = raw.lower()

    idx = 0
    while True:
        i = lower_text.find(lower_name, idx)
        if i == -1:
            return False

        left = lower_text[i - 1] if i > 0 else ""
        right = lower_text[i + len(lower_name)] if i + len(lower_name) < len(lower_text) else ""

        ok = not left.isalpha() and not right.isalpha()

        # 连字符前缀检查：判断这个 "-" 是「取代基前缀」还是「分子内连接符」。
        #
        # 关键区别：
        #   "Me-4PACz"  中 "-" 左边是 Me（取代基）→ 4PACz 只是母体，不算命中
        #   "4-PACz"    中 "-" 左边是 4（数字）   → 同一分子的连字符写法，算命中
        #   "4-PACz"    匹配 "PACz" 时，连字符是分子内连接符 → 也算命中
        #
        # 判据：看连字符左侧那个"词块"是什么。
        #   - 纯数字（4-）→ 连接符
        #   - 纯字母且长度 ≤3 且是常见取代基（Me/MeO/Ph/Cl/Br/F/OMe）→ 前缀
        #   - 其他字母 → 保守判前缀（宁可漏配，不可错配）
        if ok and left in _HYPHENS:
            ok = not _has_prefix_before_hyphen(lower_text, i)

        if ok:
            return True
        idx = i + 1


def _doi_variants(doi: str | None) -> set[str]:
    """DOI 的几种等价写法。

    canonical 表里存的是标准 DOI（`10.1021/acsami.4c13977`），
    而 paper_id 是 MinerU 的目录名（`10.1021_acsami.4c13977`）。
    两边直接比对永远匹配不上，所以把 DOI 展开成全部可能的 key：
        "10.1021/acsami.4c13977"
        "10.1021_acsami.4c13977"     ← 斜杠换下划线（MinerU 目录名）
        "acsami.4c13977"             ← 去掉前缀
    """
    if not doi:
        return set()
    d = str(doi).strip().strip(".")
    if not d:
        return set()
    out = {d, d.replace("/", "_")}
    # 去掉 10.xxxx/ 前缀
    i = d.find("/")
    if i != -1:
        tail = d[i + 1:]
        out.add(tail)
        out.add(tail.replace("/", "_"))
    # 反向：如果传进来的是下划线形式，也补斜杠形式
    if "_" in d and "/" not in d:
        parts = d.split("_", 1)
        if len(parts) == 2:
            out.add(f"{parts[0]}/{parts[1]}")
    return {x for x in out if x}


# ═══════════════════════════════════════════════════════════
# 图类型分级：只要「纯二维骨架结构式」
# ═══════════════════════════════════════════════════════════
#
# 背景：MinerU 的 `<summary>chemical</summary>` 太宽泛——实测 2584 个 chemical
# 图块里，真正是纯二维结构式的只有六成左右。其余是：
#   分子轨道图（HOMO/LUMO 云图）、ESP/静电势图、3D 球棍模型、
#   超胞/晶体结构、器件堆叠示意图、吸附能图、合成路线、带轴/键长标注的分析图。
# 这些都不是「能拿去补 SMILES 的骨架图」。
#
# 判据分两层：
#   ① caption 否决词（快、免费、召回高）—— 命中任一强否决词直接判 reject
#   ② 图像特征（兜底）—— caption 无信息时，用白底率/高饱和占比判断
#
# 为什么不只靠图像统计：实测 A_pure(纯结构) 与 D_axes(带轴标注) 特征几乎相同
# （白底 0.78 vs 0.77，高饱和 0.065 vs 0.062），分不开。caption 更可靠。

# 强否决：出现即判「不是纯二维骨架图」
FIGURE_REJECT = {
    # 量子化学可视化
    "orbital": "分子轨道图",
    "homo": "分子轨道图",
    "lumo": "分子轨道图",
    "isosurface": "等值面图",
    "electron density": "电子密度图",
    "charge density": "电荷密度图",
    "electrostatic": "静电势图",
    "esp": "静电势图",
    "potential map": "静电势图",
    "dipole": "偶极图",
    "electron transfer": "电子转移示意图",
    "charge transfer": "电荷转移示意图",
    # 三维结构
    "3d molecular": "3D 球棍模型",
    "3d structure": "3D 结构",
    "ball-and-stick": "球棍模型",
    "ball and stick": "球棍模型",
    "space-filling": "填充模型",
    "crystal": "晶体结构",
    "lattice": "晶格",
    "supercell": "超胞",
    "unit cell": "晶胞",
    "atomic arrangement": "原子排布",
    "perovskite structure": "钙钛矿结构",
    # 器件与界面
    "ito/": "器件堆叠",
    "device": "器件图",
    "device structure": "器件结构",
    "layer structure": "层结构",
    "stack": "堆叠图",
    "adsorption energy": "吸附能图",
    "adsorption": "吸附图",
    "e_ads": "吸附能图",
    "binding energy": "结合能图",
    "energy level": "能级图",
    "energy diagram": "能级图",
    # 合成与反应
    "reaction scheme": "合成路线",
    "reaction route": "合成路线",
    "synthesis": "合成路线",
    "synthetic": "合成路线",
    "nucleophilic": "反应机理",
    "mechanism": "机理图",
    # 表征
    "contact angle": "接触角",
    "droplet": "接触角",
    "wettab": "浸润性",
    "spectrum": "谱图",
    "spectra": "谱图",
    "nmr": "谱图",
    "xrd": "谱图",
    "xps": "谱图",
    "uv-vis": "谱图",
    " afm": "AFM 图",
    " sem": "SEM 图",
    " tem ": "TEM 图",
    "topography": "形貌图",
    "morphology": "形貌图",
    # 性能
    "j-v": "J-V 曲线",
    "jv curve": "J-V 曲线",
    "efficiency": "性能图",
    "stability": "稳定性图",
    "pl ": "PL 谱",
    "trpl": "TRPL",
    "molecular dynamics": "MD 图",
    "simulation": "模拟图",
    "trajectory": "轨迹图",
    "rmsd": "RMSD 图",
}

# 弱否决：出现在 caption 里但可能是复合图的一部分（如结构式旁边标了键角）
# 这些不直接 reject，而是降级标记
FIGURE_SUSPECT = {
    "bond angle": "带键角标注",
    "interatomic distance": "带键长标注",
    "distance": "带距离标注",
    "axis": "带坐标轴",
    "axes": "带坐标轴",
    "kcal/mol": "带能量标注",
    "ev": "带能级标注",
    "labeled atoms": "带原子标注",
    "side view": "多视图",
}

# 正向信号：caption 明确说明是骨架结构式
FIGURE_GOOD = (
    "chemical structure of",
    "skeletal structure",
    "structural formula",
    "chemical formula of",
    "molecular structure of",
    "chemical structures of",
    "molecular structures of",
)


def detect_layout(path: str | Path) -> str:
    """判断是单分子还是多分子并排。

    判据：宽高比。
      实测（21 张人工确认的纯二维结构式）：
        单分子：0.56 – 1.76（多数接近 1，竖版磷酸长链可到 0.56）
        多分子并排：2.98 – 3.25（论文通常把 3-4 个分子横向排开）
      中间 1.8–2.2 少见，归 unknown。

    为什么不用连通域计数（更准但更慢更脆）：
      结构式里的原子标签、键都是分离的连通块，按块计数会把一个分子数成几十个。
      宽高比虽然粗，但对「并排 N 个分子」这个布局是稳定指标。
    """
    try:
        from PIL import Image
    except ImportError:
        return "unknown"
    try:
        im = Image.open(path)
        w, h = im.size
        if h <= 0:
            return "unknown"
        ar = w / h
        if ar > 2.2:
            return "multi"
        if ar < 1.8:
            return "single"
        return "unknown"
    except Exception:  # noqa: BLE001
        return "unknown"


def classify_figure_type(caption: str) -> tuple[str, str]:
    """判断一张 chemical 图块是不是「纯二维骨架结构式」。

    返回 (label, reason)：
        good       纯二维结构式，可直接用于补 SMILES
        suspect    疑似结构式但带标注/多分子，需人工看
        reject     明确不是骨架图（轨道/ESP/3D/器件/合成/表征/性能）

    为什么 caption 优先而不是图像特征：
      实测纯结构式与「带轴标注的结构式」图像统计几乎无法区分
      （白底 0.78 vs 0.77，高饱和 0.065 vs 0.062）。
      但 caption 里前者写 "Chemical structure of X"，
      后者写 "Molecular structure diagram showing X and Z axes"。
      caption 是 VLM 对图的内容描述，信息量远高于像素统计。
    """
    if not caption:
        return "suspect", "无描述"

    low = caption.lower()

    # ① 强否决优先：即便同时有 "chemical structure" 也判 reject
    #    （"Chemical structure of ITO/MeO-CzPA2 with energy level" 就是器件图）
    for kw, tag in FIGURE_REJECT.items():
        if kw in low:
            return "reject", tag

    # ② 弱否决：多半是复合图，降级
    suspects = [tag for kw, tag in FIGURE_SUSPECT.items() if kw in low]

    # ③ 正向信号
    is_good_phrasing = any(g in low for g in FIGURE_GOOD)

    if suspects:
        return "suspect", " + ".join(sorted(set(suspects)))
    if is_good_phrasing:
        return "good", "明确为结构式"
    return "suspect", "描述笼统"


def image_features_ok(path: str | Path) -> tuple[bool, dict]:
    """图像特征兜底检查。caption 无信息时用来判断是否像纯结构式。

    纯二维骨架结构式的特征：
      - 白底为主（>0.55）
      - 高饱和像素少（<0.12）—— 有大量红蓝就是轨道/ESP/3D 图
      - 深色细线为主（线条+文字，0.01–0.20）

    局限（已知）：分不开「纯结构式」和「带轴/键长标注的结构式」。
    所以这里只做粗筛，主要判据仍是 caption。
    """
    try:
        from PIL import Image
        import numpy as np
    except ImportError:
        return True, {"skip": "no PIL/numpy"}

    try:
        im = Image.open(path).convert("RGB")
        a = np.asarray(im, dtype=np.float32)
        if a.size == 0:
            return False, {"error": "empty"}
        r, g, b = a[:, :, 0], a[:, :, 1], a[:, :, 2]
        mx, mn = a.max(2), a.min(2)
        sat = (mx - mn) / np.maximum(mx, 1)
        val = mx / 255.0

        white = float(((r > 235) & (g > 235) & (b > 235)).mean())
        vivid = float((sat > 0.35).mean())
        dark = float((val < 0.45).mean())

        feats = {"white": round(white, 3), "vivid": round(vivid, 3),
                 "dark": round(dark, 3),
                 "w": im.width, "h": im.height}

        ok = (white > 0.55) and (vivid < 0.12) and (0.005 < dark < 0.30)
        return ok, feats
    except Exception as exc:  # noqa: BLE001
        return True, {"error": str(exc)[:60]}   # 读不了就放行，别误杀


def link_figures_to_molecules(
    molecules: list[MergedMolecule],
    figures_by_paper: dict[str, list[ChemicalFigure]],
    *,
    papers_with_molecules: dict[str, list[MergedMolecule]] | None = None,
    want_types: tuple[str, ...] = ("good",),
    use_image_check: bool = True,
) -> tuple[list[FigureLink], dict]:
    """把分子名匹配到结构图。

    want_types 控制保留哪一类图：
        ("good",)            只要纯二维骨架结构式（默认，用户明确要求）
        ("good","suspect")   结构式 + 带标注的（宽松）
        ()                   不过滤

    use_image_check: 对 caption 判为 good/suspect 的图，再用图像特征兜底
        （白底率、高饱和占比）排除轨道图/ESP 图。

    返回 (links, stats)。links 里同一分子可能对应多张图（不同论文/不同角度），
    这是好事——多图交叉验证比单图可靠。
    """
    stats = {
        "n_figures": sum(len(v) for v in figures_by_paper.values()),
        "n_molecules": len(molecules),
        "by_method": {},
        "n_linked_molecules": 0,
    }

    # 每篇论文的分子集合（用于 paper_fallback）
    # ⚠️ DOI 格式陷阱：canonical 存 `10.1021/acsami.x`，paper_id 是
    #    `10.1021_acsami.x`。必须展开成全部等价写法才能对上。
    if papers_with_molecules is None:
        papers_with_molecules = {}
        for m in molecules:
            for doc in m.dois:
                for v in _doi_variants(str(doc)):
                    papers_with_molecules.setdefault(v, []).append(m)

    # 预先算出每篇论文的分子集合（按 paper_id），避免每次循环重复展开
    paper_mols_index: dict[str, list] = {}
    for m in molecules:
        for doc in m.dois:
            for v in _doi_variants(str(doc)):
                paper_mols_index.setdefault(v, []).append(m)

    # 图类型缓存：同一张图只判一次（分类要读图，重复判很慢）
    _ftype_cache: dict[str, tuple[str, str, dict, str]] = {}

    def _classify(fig) -> tuple[str, str, dict, str]:
        key = fig.abs_path or fig.image_path
        if key in _ftype_cache:
            return _ftype_cache[key]
        # 上游已判好类型（组图 manifest）→ 直接采信。见 ChemicalFigure.pre_label
        if getattr(fig, "pre_label", ""):
            label = fig.pre_label
            reason = fig.pre_reason or "上游预判"
            feats: dict = {}
            layout = detect_layout(fig.abs_path) if fig.exists else "unknown"
            _ftype_cache[key] = (label, reason, feats, layout)
            return _ftype_cache[key]
        label, reason = classify_figure_type(fig.caption)
        feats: dict = {}
        layout = "unknown"
        if fig.exists:
            layout = detect_layout(fig.abs_path)
            # 图像兜底：caption 判 good 但图看着像轨道/ESP 图时降级
            if use_image_check and label in ("good", "suspect"):
                ok, feats = image_features_ok(fig.abs_path)
                if not ok and label == "good":
                    label, reason = "suspect", f"{reason}，但图像特征异常"
        _ftype_cache[key] = (label, reason, feats, layout)
        return _ftype_cache[key]

    def _accept(fig) -> tuple[bool, str, str, dict, str]:
        """要不要保留这张图。want_types 为空时全部保留。"""
        label, reason, feats, layout = _classify(fig)
        if not want_types:
            return True, label, reason, feats, layout
        return label in want_types, label, reason, feats, layout

    links: list[FigureLink] = []
    linked_keys: set[str] = set()

    for m in molecules:
        names = [m.name_primary] + [n for n in m.names_all if n != m.name_primary]

        for paper_id, figs in figures_by_paper.items():
            # 该论文里出现了这个分子的哪些写法
            paper_mols = paper_mols_index.get(paper_id) or []
            if not any(x.molecule_key == m.molecule_key for x in paper_mols):
                continue

            for fig in figs:
                # 策略 1：描述里有分子名
                hit_name = next((n for n in names if _name_in_text(n, fig.caption)), None)
                if hit_name:
                    _ok, _ft, _fr, _ff, _fl = _accept(fig)
                    if not _ok:
                        continue
                    links.append(FigureLink(
                        molecule_key=m.molecule_key,
                        molecule_name=m.name_primary,
                        molecule_name_raw=hit_name,
                        paper_id=paper_id,
                        image_path=fig.image_path,
                        abs_path=fig.abs_path,
                        image_exists=fig.exists,
                        caption=fig.caption,
                        method="caption_match",
                        confidence=1.0,
                        figure_type=_ft,
                        figure_reason=_fr,
                        layout=_fl,
                        image_features=_ff,
                    ))
                    linked_keys.add(m.molecule_key)
                    continue

                # 策略 2：描述里没有，但**紧邻**的少量行里有
                #
                # 收紧原因：实测 neighbor 取 12 行时会把同页其他分子的名字带进来，
                # 造成 "V1036 匹配到 caption 写着 C4 的图" 这种误配。
                # 结构图的图片引用通常紧跟 details 块（1-3 行内），所以只取前后 4 行。
                # 而且要求该名字在 caption 里**没有**出现别的分子名（反向排除）。
                ctx_lines = fig.neighbor_lines
                ctx = "\n".join(ctx_lines)
                hit_ctx = next((n for n in names if _name_in_text(n, ctx)), None)
                if hit_ctx:
                    # 反向排除：如果 caption 里出现了别的候选名字，说明这张图不是它的
                    other = next(
                        (n for n in names if n != hit_ctx and _name_in_text(n, fig.caption)),
                        None,
                    )
                    if other:
                        continue
                    _ok, _ft, _fr, _ff, _fl = _accept(fig)
                    if not _ok:
                        continue
                    links.append(FigureLink(
                        molecule_key=m.molecule_key,
                        molecule_name=m.name_primary,
                        molecule_name_raw=hit_ctx,
                        paper_id=paper_id,
                        image_path=fig.image_path,
                        abs_path=fig.abs_path,
                        image_exists=fig.exists,
                        caption=fig.caption,
                        method="adjacency",
                        confidence=0.6,
                        figure_type=_ft,
                        figure_reason=_fr,
                        layout=_fl,
                        image_features=_ff,
                        notes=["名字在上下文而非描述里，可能对应邻近的其他分子"],
                    ))
                    linked_keys.add(m.molecule_key)

    # 策略 3：该论文只有唯一分子 → 全部 chemical 图都挂上（低置信）
    for m in molecules:
        if m.molecule_key in linked_keys:
            continue
        for paper_id, figs in figures_by_paper.items():
            paper_mols = paper_mols_index.get(paper_id) or []
            uniq = {x.molecule_key: x for x in paper_mols}
            if len(uniq) == 1 and m.molecule_key in uniq:
                for fig in figs:
                    if not fig.image_path:
                        continue
                    _ok, _ft, _fr, _ff, _fl = _accept(fig)
                    if not _ok:
                        continue
                    links.append(FigureLink(
                        molecule_key=m.molecule_key,
                        molecule_name=m.name_primary,
                        molecule_name_raw=None,
                        paper_id=paper_id,
                        image_path=fig.image_path,
                        abs_path=fig.abs_path,
                        image_exists=fig.exists,
                        caption=fig.caption,
                        method="paper_fallback",
                        confidence=0.3,
                        figure_type=_ft,
                        figure_reason=_fr,
                        layout=_fl,
                        image_features=_ff,
                        notes=["该论文只有唯一分子，按整篇兜底"],
                    ))
                linked_keys.add(m.molecule_key)
                break

    for l in links:
        stats["by_method"][l.method] = stats["by_method"].get(l.method, 0) + 1
    by_type: dict[str, int] = {}
    for l in links:
        by_type[l.figure_type] = by_type.get(l.figure_type, 0) + 1
    stats["by_figure_type"] = by_type
    by_layout: dict[str, int] = {}
    for l in links:
        by_layout[l.layout] = by_layout.get(l.layout, 0) + 1
    stats["by_layout"] = by_layout
    stats["n_rejected"] = sum(
        1 for v in _ftype_cache.values() if v[0] == "reject"
    )
    stats["n_linked_molecules"] = len(linked_keys)
    stats["link_rate"] = (
        round(len(linked_keys) / len(molecules), 3) if molecules else 0.0
    )
    return links, stats


# ═══════════════════════════════════════════════════════════
# 导出
# ═══════════════════════════════════════════════════════════

def export_figures(
    links: list[FigureLink],
    out_dir: Path,
    *,
    min_confidence: float = 0.6,
    limit: int | None = None,
    split_layout: bool = True,
) -> int:
    """把高置信匹配的图片复制到 out_dir，文件名带分子名便于人工看。

    split_layout=True 时按版式分子目录：
        figures/single/<分子名>__<paper>__<n>.jpg   单分子，可直接送 OCSR
        figures/multi/<分子名>__<paper>__<n>.jpg    多分子并排，需先切分

    为什么要分子目录：多分子并排的图直接送 MolScribe/MolParser 的单分子模式
    会识别失败或只认出其中一个。分开存，下游就能按版式选不同处理路径。
    """
    import shutil

    out_dir.mkdir(parents=True, exist_ok=True)
    n = 0
    seen: set[tuple[str, str]] = set()

    for l in links:
        if l.confidence < min_confidence or not l.image_exists:
            continue
        key = (l.molecule_key or "", l.image_path)
        if key in seen:
            continue
        seen.add(key)

        src = Path(l.abs_path) if l.abs_path else Path(l.image_path)
        if not src.exists():
            continue

        target_dir = out_dir
        if split_layout:
            target_dir = out_dir / (l.layout if l.layout in ("single", "multi") else "unknown")
            target_dir.mkdir(parents=True, exist_ok=True)

        safe_name = re.sub(r"[^A-Za-z0-9._-]+", "_", (l.molecule_name or "unknown"))
        suffix = src.suffix or ".jpg"
        dst = target_dir / f"{safe_name}__{l.paper_id[:24]}__{n:04d}{suffix}"
        try:
            shutil.copy2(src, dst)
            n += 1
            if limit and n >= limit:
                break
        except Exception as exc:  # noqa: BLE001
            log.debug("复制失败 %s: %s", src, exc)
    return n


def summary_by_molecule(links: list[FigureLink]) -> dict[str, dict]:
    """每个分子有几张图、最高置信多少。给人看的汇总。"""
    out: dict[str, dict] = {}
    for l in links:
        if not l.molecule_key:
            continue
        d = out.setdefault(l.molecule_key, {
            "molecule_name": l.molecule_name,
            "n_figures": 0,
            "max_confidence": 0.0,
            "methods": set(),
            "papers": set(),
        })
        d["n_figures"] += 1
        d["max_confidence"] = max(d["max_confidence"], l.confidence)
        d["methods"].add(l.method)
        d["papers"].add(l.paper_id)
    for d in out.values():
        d["methods"] = sorted(d["methods"])
        d["papers"] = sorted(d["papers"])
    return out

"""samsx 回归测试：语料接入 + 章节识别 + 图索引。

## 为什么要有这个文件

`samsx` 之前的验证全靠「跑一遍看看输出对不对」，没有任何断言。
2026-11-25 换语料时暴露的正是这类问题的代价：

- `discover_papers` 只认旧目录布局 → 新语料静默返回 **0 篇**，
  命令退出码仍是 0，看起来"跑成功了"
- `_classify_section` 认不出 `## 1. Introduction` → 58% 的论文
  全部 section 停在 `front`，排序加权失效，但没有任何报错
- SI 漏转 → 器件数据缺 26.8%，也是静默的

这三个都是「静默降级」，靠人眼抽查发现太晚。所以这里把它们变成断言。

## 跑法

    cd scripts
    python tests/test_corpus.py

不依赖 pytest（本机 venv 没装），纯 assert + 打印。
"""

from __future__ import annotations

import sys
from pathlib import Path

# 让 `python tests/test_corpus.py` 也能 import samsx
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from samsx import config, corpus, segment  # noqa: E402

PASS = 0
FAIL = 0


def check(name: str, cond: bool, detail: str = "") -> None:
    global PASS, FAIL
    if cond:
        PASS += 1
        print(f"  ok   {name}")
    else:
        FAIL += 1
        print(f"  FAIL {name}" + (f"  ← {detail}" if detail else ""))


# ── 1. 章节识别 ───────────────────────────────────────────

def test_section_classifier() -> None:
    """编号标题必须能识别。这是 58% 论文的实际情况。"""
    print("\n[1] 章节识别（编号标题）")
    cases = [
        ("# 1. Introduction", "introduction"),
        ("## 2. Results and Discussion", "results"),
        ("# 3. Conclusion", "conclusion"),
        ("### 2.1 Device Fabrication", "method"),
        ("## IV. Results", "results"),
        ("## A. Synthesis", "method"),
        ("## References", "backmatter"),
        ("# Abstract", "abstract"),
        ("# Supporting Information", "backmatter"),
        ("## Experimental Section", "method"),
        ("# Materials and Methods", "method"),
    ]
    for heading, want in cases:
        got = segment._classify_section(heading)
        check(f"{heading!r} → {want}", got == want, f"得到 {got!r}")

    # 非标题不该被误判
    check("正文行不判章节", segment._classify_section("We measured PCE of 25.3%.") is None)


# ── 2. 布局探测 ───────────────────────────────────────────

def test_layout_detection() -> None:
    print("\n[2] 语料布局探测")
    layout = corpus.detect_layout(config.CORPUS_ROOT)
    check(f"新语料识别为 paper_data（得到 {layout}）", layout == "paper_data")
    legacy = corpus.detect_layout(config.LEGACY_MARKDOWN_ROOT)
    check(f"旧语料识别为 legacy（得到 {legacy}）", legacy == "legacy")


# ── 3. 论文发现 ───────────────────────────────────────────

def test_discovery() -> None:
    print("\n[3] 论文发现")
    papers = corpus.discover_papers(config.CORPUS_ROOT, backend="paper_data")
    check(f"新语料 ≥400 篇（得到 {len(papers)}）", len(papers) >= 400)

    if papers:
        p = papers[0]
        check("论文有 main_path", bool(p.main_path))
        check("main_path 指向存在的文件", Path(p.main_path).exists())
        check("正文非空", p.n_main_chars > 0)

    with_si = sum(1 for p in papers if p.si_paths)
    check(f"至少 250 篇挂到旧 SI（得到 {with_si}）", with_si >= 250,
          "SI 是新语料漏转的部分，装着 26.8% 的 PCE 数据")

    # SI 路径必须真实存在，不能是空字符串
    bad = [p.paper_id for p in papers if p.si_paths
           and not all(Path(s).exists() for s in p.si_paths)]
    check("所有 SI 路径真实存在", not bad, f"坏路径：{bad[:3]}")

    legacy = corpus.discover_papers(config.LEGACY_MARKDOWN_ROOT, backend="legacy")
    check(f"legacy 后端仍可用（得到 {len(legacy)} 篇）", len(legacy) >= 400)


# ── 4. 切块 ───────────────────────────────────────────────

def test_segmentation() -> None:
    print("\n[4] 切块")
    papers = corpus.discover_papers(config.CORPUS_ROOT, backend="paper_data", limit=5)
    if not papers:
        check("有论文可切", False)
        return

    total = 0
    sections: set[str] = set()
    for p in papers:
        chunks = segment.segment_paper(p)
        total += len(chunks)
        sections |= {c.section for c in chunks}
        for c in chunks:
            check(f"{p.paper_id} chunk 有 text", bool(c.text))
            break

    check(f"5 篇切出 ≥150 块（得到 {total}）", total >= 150)
    check("章节不止 front（编号标题修复生效）",
          "results" in sections or "method" in sections,
          f"实际 section: {sections}")

    # 有 SI 的论文，块数应该明显多于只有正文的
    with_si = [p for p in papers if p.si_paths]
    if with_si:
        p = with_si[0]
        n_all = len(segment.segment_paper(p))
        n_main = len(segment.segment_paper(
            segment.Paper(**{**p.to_dict(), "si_paths": []})))
        check(f"挂 SI 后块数增加（{n_main} → {n_all}）", n_all > n_main)


# ── 5. 图索引 ─────────────────────────────────────────────

def test_figures() -> None:
    print("\n[5] 图索引")
    from samsx import figindex

    # 组图：已知 231 张 saved
    pids = [p.paper_id for p in
            corpus.discover_papers(config.CORPUS_ROOT, backend="paper_data", limit=60)]
    groups = figindex.scan_all(pids, config.CORPUS_ROOT, prefer_groups=True)
    n = sum(len(v) for v in groups.values())
    check(f"前 60 篇有组图（得到 {n} 张）", n > 0)

    if n:
        fig = next(iter(groups.values()))[0]
        check("组图带 pre_label", bool(fig.pre_label))
        check("组图文件存在", fig.exists, fig.abs_path)

    # 回落：content_list
    panels = figindex.scan_all(pids, config.CORPUS_ROOT, prefer_groups=False)
    check(f"content_list 回落有面板（得到 {sum(len(v) for v in panels.values())} 张）",
          sum(len(v) for v in panels.values()) > 0)


# ── 6. 静默失败防护 ───────────────────────────────────────

def test_no_silent_empty() -> None:
    """空结果必须显式暴露，不能返回空列表还装作成功。"""
    print("\n[6] 静默失败防护")
    bogus = Path("C:/__definitely_not_a_corpus__")
    got = corpus.discover_papers(bogus, backend="auto")
    check("不存在的语料根返回空", got == [], f"得到 {len(got)} 篇")
    check("不存在的根布局识别为 unknown",
          corpus.detect_layout(bogus) == "unknown")


def main() -> int:
    if not config.CORPUS_ROOT.exists():
        print("=" * 60)
        print("跳过：未找到语料（SAMSX_CORPUS / SAMSX_AI_LAB_DATA 未设置）")
        print(f"  当前指向: {config.CORPUS_ROOT}")
        print("本文件测的是语料接入层，需要 441 篇 MinerU 产物才能在本地跑。")
        print("只验证发布数据的话：python tests/test_release_data.py")
        print("=" * 60)
        return 0

    print("=" * 60)
    print("samsx 回归测试")
    print(f"  新语料: {config.CORPUS_ROOT}")
    print(f"  旧语料: {config.LEGACY_MARKDOWN_ROOT}")
    print("=" * 60)

    test_section_classifier()
    test_layout_detection()
    test_discovery()
    test_segmentation()
    test_figures()
    test_no_silent_empty()

    print("\n" + "=" * 60)
    print(f"通过 {PASS} / 失败 {FAIL}")
    print("=" * 60)
    return 0 if FAIL == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())

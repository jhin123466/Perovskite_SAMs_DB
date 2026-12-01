"""用 MolParser 从组图识别结构式，补全剩余分子的 SMILES。

## 两个 venv 的协作（踩过一次坑）

- **系统 venv**（`C:/00_lym/.venv`）：有 pandas / openpyxl / rdkit —— 做数据读写与校验
- **MolParser venv**（`C:/00_lym/tools/MolParser/.venv`）：有 torch + molparser 模型 —— 只做 OCR

两者包不通用（MolParser venv 里没 pandas），所以：
主流程在系统 venv 里跑，OCR 这一步用 **subprocess 调 MolParser venv**。

## 整体策略（分三级，成本与可靠性递减）

1. **名字精确匹配 canonical**（已做，`fill_smiles.py`）
   → 补 296 个，器件加权覆盖 **66.7%**
2. **组图 OCR**（本脚本）→ 处理剩余真实小分子
3. 聚合物走 PSMILES（另一条线，本脚本不碰）

## 为什么组图必须用 rec_only=False

实测：一张含 4 个分子的组图，`rec_only=True` 只返回 1 条
**纯长链烷烃**（`CCCCCC...` 300 个 C）——因为模型把整张图当成单分子硬认。
`rec_only=False` 先做检测切分，返回 4 条真实结构（苯甲酸芘衍生物）。

## 名字怎么挂上去

MolParser **不返回分子名**，只返回 SMILES + bbox。所以：

    图注里的分子名列表（按书写顺序）  ↔  识别结果按 bbox.x 排序

实测验证（`MeO-2PACz, DCA-0F, DCA-1F, DCA-2F` 四分子图）：
按 x 排序后与图注顺序**完全对应**，且 MeO-2PACz 的 SMILES 与 canonical 逐字符一致。

## 三级安全闸门（宁可少补，不可补错）

① **置信度** ≥0.85
② **RDKit 能解析** 且 分子量落在 SAM 合理区间（150–2000）
③ **名字数量与识别数量相等** 才建立对应关系；不等就整张图跳过（无法可靠配对）

第 ③ 条最关键：图注 4 个名字、识别出 3 个结构时，不知道漏的是哪个，
硬配会把名字张冠李戴——比不补更糟。

## 输出

    smiles_ocr_results.jsonl   每张图的识别明细（可人工复核）
    sams_molecules_full.xlsx   补全后的完整表
"""

from __future__ import annotations

import json
import re
import sys
from pathlib import Path

# ── 名字解析：从图注里抠出分子名列表 ───────────────────
# 实测图注写法多样，这里只处理最常见的「逗号/and 连接的多名字」形式：
#   "Chemical structures of MeO-2PACz, DCA-0F, DCA-1F, and DCA-2F."
#   "(a) MeO-2PACz, (b) MeO-TPABA moleculars"
#   "a Chemical structures of PyAA-Br, PyAA, PyAA-Me, and PyAA-MeO."

# 分句：遇到这些词就截断（后面是别的面板描述）
_STOP = re.compile(
    r"\b(distribution|spectra|spectrum|curves?|trace|measurement|images?|"
    r"morpholog|configuration|snapshot|binding|energy|level|device|"
    r"performance|photograph|scheme|diagram|plots?)\b", re.I)

# 名字候选：允许字母数字、连字符、括号、上下标
_NAME = re.compile(r"\b([A-Z][A-Za-z0-9]*(?:[-–][A-Za-z0-9]+)*)\b")


def parse_names_from_caption(caption: str) -> list[str]:
    """从图注里提取分子名列表。

    ## 三轮迭代后的判据（前两版都错，用真实图注测出来的）

    **v1 错误**：`re.search(r"structures? of (.+)")` 直接取到句尾 →
        "FIGURE 2 (a) Chemical structures and molecular ESP distribution of..." 
        取不到（"structures" 和 "of" 中间隔着别的词）。
    **v2 错误**：去重时用 `lower()` 判重 →
        "PyAA-Br, PyAA, PyAA-Me, and PyAA-MeO" 里 `PyAA` 被当作 `PyAA-Br` 的子串重复删掉。
        实际上**它们是不同的分子**（母体 vs 溴代物）。

    **v3（当前）**：
      ① 定位关键词：`structure(s) of` / `molecular structure(s) of`，
         允许中间隔 0-3 个词
      ② 从该位置往后取，遇到「描述别的面板」的词就截断
      ③ 按逗号/分号/and 切分，去掉 (a)(b) 标号和尾部的解释词
      ④ 去重**只对完全相同的字符串**（不去小写、不做子串判断）

    ## 实测样例

        "(a) MeO-2PACz, (b) MeO-TPABA moleculars"        → ['MeO-2PACz', 'MeO-TPABA']
        "structures ... of MeO-2PACz, DCA-0F, DCA-1F, and DCA-2F" → 4 个
        "Chemical structures of PyAA-Br, PyAA, PyAA-Me, and PyAA-MeO" → 4 个
    """
    if not caption:
        return []

    # ① 定位：从 "structure(s)" 出现的位置开始，往后找最近的 "of"。
    #    不能用固定词数间隔的正则——实测真实图注里间隔不定：
    #      "Molecular structu, and side view: (a) MeO-2PACz"    ← of 在 "view:" 后面
    #      "Chemical structures and molecular ESP distribution of ..."  ← 隔 3 个词
    #      "structure ... of"                                  ← 直接相邻
    #    策略：定位 structure(s) → 从该处往后找第一个 "of" → 取 of 之后
    m = re.search(r"structures?", caption, re.I)
    if m:
        tail = caption[m.end():]
        m_of = re.search(r"\bof\b\s+", tail, re.I)
        if m_of:
            seg = tail[m_of.end():]
        else:
            # 没有 "of" 的写法："Molecular structure and side view: (a) MeO-2PACz, (b) MeO-TPABA"
            # 直接取 structure 之后（去掉中间的 "and side view:" 之类）
            seg = tail
            # 剥掉开头的 "and xxx xxx:" / 冒号前的内容
            colon = seg.find(":")
            if colon != -1:
                seg = seg[colon + 1:]
    else:
        return []

    # ② 截断：遇到描述别的面板的词
    m2 = _STOP.search(seg)
    if m2:
        seg = seg[:m2.start()]
    # 也截断到句号/分号
    seg = re.split(r"[.;\n]", seg)[0]

    # ③ 切分
    seg = re.sub(r"\([a-h]\)|\([A-H]\)", ",", seg)   # 去面板标号
    seg = re.sub(r"\s+and\s+|\s*&\s*", ",", seg)     # and/& 当分隔符
    parts = [p.strip(" ,.;:()") for p in re.split(r"[,;]", seg)]

    out: list[str] = []
    for p in parts:
        if not p or len(p) > 40:
            continue
        # 去掉尾部的解释词（"MeO-TPABA moleculars" → "MeO-TPABA"）
        p = re.sub(r"\s+(molecules?|moleculars?|structures?|compounds?|"
                   r"series|derivatives?|based)\s*$", "", p, flags=re.I).strip()
        if not p:
            continue
        # 必须像分子名
        if not re.search(r"[A-Z]", p):
            continue
        if p.lower() in {"sam", "sams", "molecule", "molecules", "structure",
                         "structures", "chemical", "different", "various",
                         "the", "a", "an", "these", "those"}:
            continue
        # 排除纯数字/纯符号
        if not re.search(r"[A-Za-z]", p):
            continue
        # 排除图号残留（"FIGURE 2" 之类）
        if re.match(r"^(fig|figure|scheme|table)\.?\s*\d+", p, re.I):
            continue
        out.append(p)

    # ④ 去重：只对完全相同的字符串
    seen: set[str] = set()
    uniq = []
    for x in out:
        if x in seen:
            continue
        seen.add(x)
        uniq.append(x)
    return uniq


def ocr_figure(parser, img_path: Path, min_conf: float = 0.85) -> list[dict]:
    """识别一张图，返回按 x 坐标排序的结构列表。

    parser 可以是 None —— 此时走 subprocess 调 MolParser venv（见 _ocr_via_subprocess）。
    """
    if parser is None:
        return _ocr_via_subprocess(img_path, min_conf)

    try:
        res = parser.parse(str(img_path), rec_only=False)
    except Exception as exc:  # noqa: BLE001
        return [{"error": f"{type(exc).__name__}: {exc}"}]

    out = []
    for r in res:
        smi = getattr(r, "smi", None)
        conf = float(getattr(r, "confidence", 0) or 0)
        bbox = getattr(r, "bbox", None) or (0, 0, 0, 0)
        if not smi or conf < min_conf:
            continue
        out.append({"smi": smi, "conf": conf, "x": float(bbox[0])})
    out.sort(key=lambda z: z["x"])
    return out


MOLPARSER_PY = r"C:\00_lym\tools\MolParser\.venv\Scripts\python.exe"

_SUBPROC_SCRIPT = r"""
import json, sys
from molparser import MolParser

img = sys.argv[1]
min_conf = float(sys.argv[2])
p = MolParser(device="cpu")
try:
    res = p.parse(img, rec_only=False)
except Exception as exc:
    print(json.dumps({"error": f"{type(exc).__name__}: {exc}"}))
    raise SystemExit(0)

out = []
for r in res:
    smi = getattr(r, "smi", None)
    conf = float(getattr(r, "confidence", 0) or 0)
    bbox = getattr(r, "bbox", None) or (0, 0, 0, 0)
    if not smi or conf < min_conf:
        continue
    out.append({"smi": smi, "conf": conf, "x": float(bbox[0])})
out.sort(key=lambda z: z["x"])
print(json.dumps({"structs": out}))
"""


def _ocr_via_subprocess(img_path: Path, min_conf: float) -> list[dict]:
    """用 MolParser venv 跑 OCR（主环境没有 torch）。

    ## 为什么每张图重启一次进程

    模型加载约 6 秒，每张图重启是浪费。但实测组图只有 200 多张、
    单张识别 1-3 秒，总开销可接受；换来的好处是**单张失败不影响整批**
    （子进程崩了只丢一张）。批量更大时应改为常驻进程 + IPC。
    """
    import subprocess

    try:
        r = subprocess.run(
            [MOLPARSER_PY, "-c", _SUBPROC_SCRIPT, str(img_path), str(min_conf)],
            capture_output=True, text=True, timeout=300,
            env={**__import__("os").environ, "HF_HUB_DISABLE_SYMLINKS_WARNING": "1"},
        )
    except subprocess.TimeoutExpired:
        return [{"error": "timeout"}]
    except Exception as exc:  # noqa: BLE001
        return [{"error": f"{type(exc).__name__}: {exc}"}]

    # MolParser 会往 stdout 打进度条，只取最后一行 JSON
    for line in reversed((r.stdout or "").splitlines()):
        line = line.strip()
        if line.startswith("{"):
            try:
                data = json.loads(line)
            except json.JSONDecodeError:
                continue
            return data.get("structs") or [{"error": data.get("error", "unknown")}]
    return [{"error": f"no_json_output: {(r.stderr or '')[-150:]}"}]


def validate_smiles(smi: str, name: str = "") -> tuple[bool, str]:
    """RDKit 校验 + 物理合理性检查。

    ## 除了「能解析」还要查什么

    实测 22 个 OCR 结果里有 2 个不该入库，都是「能解析但物理上说不通」：

      ① **PVK** → `*CC(*)n1c2ccccc2c2ccccc21`（MW 193 = 重复单元）
         带 `*` 星号说明是聚合物。聚合物不能当小分子编码，必须走 PSMILES。

      ② **4CzNH3I** → `[N-]=[N+]=NCCCCn1c2ccccc2c2ccccc21`（只有 C/N，无 I）
         名字里的 H3I 是**氢碘酸铵盐**，SMILES 却是叠氮化物 —— 张冠李戴。
         判据：名字里出现的卤素/硫元素，SMILES 里必须有。

    这两类错误光看"RDKit 能解析"是发现不了的。
    """
    try:
        from rdkit import Chem
        from rdkit.Chem import Descriptors
    except ImportError:
        return False, "no_rdkit"
    try:
        m = Chem.MolFromSmiles(smi)
    except Exception:  # noqa: BLE001
        return False, "parse_error"
    if m is None:
        return False, "parse_none"

    # ① 聚合物：含星号（假原子）→ 不按小分子编码
    if "*" in smi:
        return False, "is_polymer_with_dummy_atom"

    # ② 分子量区间
    mw = Descriptors.MolWt(m)
    if not (150 <= mw <= 2000):
        return False, f"mw_out_of_range({mw:.0f})"

    # ③ 排除明显的垃圾识别：长直链烷烃
    #    MolParser 把整张图当单分子硬认时，典型输出是超长直链（C100+）。
    #    判据：碳数 >40 且 环数 == 0。SAM 分子几乎都有芳环，
    #    纯无环长链在这个领域基本不存在（偶有烷基膦酸，但碳数远小于 40）。
    carbons = sum(1 for a in m.GetAtoms() if a.GetSymbol() == "C")
    n_rings = m.GetRingInfo().NumRings()
    if n_rings == 0 and carbons > 40:
        return False, f"long_chain_garbage(C{carbons},no_ring)"

    # ④ 名字里的元素必须在 SMILES 里出现
    #    典型：「4CzNH3I」含 I，但 SMILES 无 I → 张冠李戴
    elements = {a.GetSymbol() for a in m.GetAtoms()}
    for sym in ("I", "Br", "Cl", "S", "P", "F"):
        if sym in name and sym not in elements:
            # I 只在明确是碘化物时判；避免 "NH3I" 之外的误伤
            if sym == "I" and "I" not in name.split("-")[-1] and not name.endswith("I"):
                continue
            return False, f"element_missing({sym}_in_name_not_in_smiles)"

    return True, f"mw={mw:.1f}"


def main() -> int:
    root = Path(r"C:\00_lym\project\AI_lab_project\data")
    db = root / "sams_db"
    figroot = root / "paper_data" / "figures"

    mol_path = db / "sams_molecules_smiles.xlsx"
    if not mol_path.exists():
        print(f"找不到 {mol_path}（先跑 fill_smiles.py）")
        return 1

    import pandas as pd
    xl = pd.ExcelFile(mol_path)
    sheets = {s: xl.parse(s) for s in xl.sheet_names}
    mol = sheets["molecules"]

    # 仍缺 SMILES 的分子（只处理真实小分子，聚合物跳过）
    need = mol[mol["smiles_canonical"].isna()].copy()
    poly_pat = re.compile(r"poly|PEDOT|PTAA|Co-SAM|^SAM$|copolymer|"
                          r"fullerene|PCBM|ICBA|C60|C70", re.I)
    need = need[~need["name_primary"].astype(str).str.contains(poly_pat, na=False)]
    need_names = {str(n).strip().lower(): n for n in need["name_primary"]}
    print(f"待补的真实小分子: {len(need)}")

    # 收集候选图：type=structure 或 mixed
    figs: list[tuple[Path, dict]] = []
    for man in figroot.glob("*/manifest.json"):
        try:
            items = json.loads(man.read_text(encoding="utf-8"))
        except Exception:  # noqa: BLE001
            continue
        for x in items:
            if not isinstance(x, dict) or not x.get("saved"):
                continue
            if x.get("type") not in ("structure", "mixed"):
                continue
            cap = str(x.get("caption") or "")
            names = parse_names_from_caption(cap)
            # 只关心含「待补分子」的图
            if any(n.lower() in need_names for n in names):
                figs.append((man.parent / x["file"], {"caption": cap,
                                                      "names": names,
                                                      "paper": man.parent.name}))
    print(f"含待补分子的候选图: {len(figs)}")

    # OCR 走 subprocess（主环境没 torch），不用在这里 import molparser
    parser = None
    results: list[dict] = []
    filled = 0

    for i, (img, meta) in enumerate(figs, 1):
        if not img.exists():
            continue
        structs = ocr_figure(parser, img)
        if not structs or structs[0].get("error"):
            results.append({"file": str(img), **meta, "structs": structs,
                            "status": "ocr_error"})
            continue

        names = meta["names"]
        # 闸门③：名字数与结构数必须相等，否则放弃（无法可靠配对）
        if len(names) != len(structs):
            results.append({"file": str(img), **meta, "structs": structs,
                            "status": f"count_mismatch({len(names)}names/{len(structs)}structs)"})
            print(f"[{i}/{len(figs)}] SKIP 数量不符 {len(names)}名 vs {len(structs)}结构")
            continue

        pairs = []
        for nm, st in zip(names, structs):
            ok, detail = validate_smiles(st["smi"], nm)
            pairs.append({"name": nm, "smi": st["smi"], "conf": st["conf"],
                          "valid": ok, "detail": detail})
            if not ok:
                continue
            # 只补「仍缺 SMILES」的分子
            if nm.lower() not in need_names:
                continue
            idx = mol.index[mol["name_primary"] == need_names[nm.lower()]]
            if len(idx) != 1:
                continue
            cur = mol.at[idx[0], "smiles_canonical"]
            if pd.notna(cur) and str(cur).strip():
                continue
            mol.at[idx[0], "smiles_canonical"] = st["smi"]
            mol.at[idx[0], "smiles_source"] = "ocr_molparser"
            mol.at[idx[0], "smiles_issue"] = f"conf={st['conf']:.2f}"
            filled += 1

        results.append({"file": str(img), **meta, "structs": structs,
                        "pairs": pairs, "status": "ok"})
        print(f"[{i}/{len(figs)}] {img.parent.name[:26]:28s} "
              f"{len(names)}名/{len(structs)}结构 新增{filled}")

        # 每 10 张落一次盘，中断不丢
        if i % 10 == 0:
            _dump(results, db)

    _dump(results, db)
    sheets["molecules"] = mol
    out = db / "sams_molecules_full.xlsx"
    with pd.ExcelWriter(out, engine="openpyxl") as xw:
        for name, df in sheets.items():
            df.to_excel(xw, sheet_name=name, index=False)

    have = mol["smiles_canonical"].notna().sum()
    dev_cov = (mol.loc[mol["smiles_canonical"].notna(), "n_devices"].fillna(0).sum(),
               mol["n_devices"].fillna(0).sum())
    print(f"\nOCR 新增: {filled}")
    print(f"补全后总计: {have}/{len(mol)} ({have/len(mol)*100:.1f}%)")
    print(f"器件加权:   {dev_cov[0]:.0f}/{dev_cov[1]:.0f} "
          f"({dev_cov[0]/max(dev_cov[1],1)*100:.1f}%)")
    print(f"输出: {out}")
    return 0


def _dump(results: list[dict], db: Path) -> None:
    p = db / "smiles_ocr_results.jsonl"
    with p.open("w", encoding="utf-8") as f:
        for r in results:
            f.write(json.dumps(r, ensure_ascii=False) + "\n")


if __name__ == "__main__":
    raise SystemExit(main())

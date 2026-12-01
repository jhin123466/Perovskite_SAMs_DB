"""用 OPSIN 把 IUPAC 全名解析成 SMILES，再用 InChIKey 做正确归并。

## 为什么需要 OPSIN

数据里同一分子有多种写法，只靠名字归一化合并不了：

    "Me-4PACz"                                                 ← 简写，497 器件
    "[4-(3,6-dimethyl-9H-carbazol-9-yl)butyl]phosphonic acid"   ← IUPAC 全名，0 器件

归一化后是两个完全不同的字符串，`reconcile` 只能当两个分子。
之前已用 canonical 库补了 296 个 SMILES，但那只覆盖「名字恰好和旧库一致」的。
剩下 507 个 IUPAC 全名条目仍然没有结构。

**OPSIN**（Open Parser for Systematic IUPAC Nomenclature，Cambridge）能把
IUPAC 名确定性地解析成结构——这是化学上唯一正确的做法，不是字符串猜测。

## 为什么要先装 JDK

OPSIN 是 Java 工具。本机原来没有 Java，通过 `pip install install-jdk` +
`jdk.install('21', vendor='Adoptium')` 装到了 `C:\\Users\\1\\.jdk\\jdk-21.0.13.1+2`。
OPSIN jar 在 `C:\\00_lym\\tools\\opsin\\opsin.jar`。

## 实测能力（关键验证）

    "(4-(7H-dibenzo[c,g]carbazol-7-yl)butyl)phosphonic acid"
      → C1=CC=CC=2C=CC=3N(...)CCCCP(O)(O)=O          ← 丁基链
    "(4-(7H-dibenzo[c,g]carbazol-7-yl)phenyl)phosphonic acid"
      → C1=CC=CC=2C=CC=3N(...)C5=CC=C(C=C5)P(O)(O)=O  ← 苯基直连

两者被正确区分。这点很重要——用户曾以为后者是 4PADCB，实际不是
（4PADCB 是丁基链，MW 403.42；苯基版 MW 375 左右）。OPSIN 不会张冠李戴。

## 三级归并（最终版）

① **InChIKey**（27 字符完整值）—— 最严格，同结构必同 key
② **InChIKey 骨架段**（前 14 字符）+ 名字相似 —— 立体异构体/盐形式
③ 归一化名 —— 无结构时的兜底

## 输出

    SAMs_final.xlsx
      ├── SAMs          最终 SAM 表（InChIKey 归并后）
      ├── components    重映射后的器件×分子关联
      ├── merge_log     每个归并组明细
      └── opsin_fail    OPSIN 解析失败的名单（人工核）
"""

from __future__ import annotations

import os

import json
import re
import subprocess
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from samsx.reconcile import normalize_name  # noqa: E402

DB = Path(os.environ.get("SAMSX_DB", r"C:\00_lym\project\AI_lab_project\data\sams_db"))
JAVA = r"C:\Users\1\.jdk\jdk-21.0.13.1+2\bin\java.exe"
OPSIN_JAR = r"C:\00_lym\tools\opsin\opsin.jar"
CACHE = DB / "_opsin_cache.json"


def _java_exe() -> str:
    if Path(JAVA).exists():
        return JAVA
    # 退路：从 .jdk 目录里找
    base = Path(r"C:\Users\1\.jdk")
    if base.exists():
        for d in sorted(base.iterdir(), reverse=True):
            p = d / "bin" / "java.exe"
            if p.exists():
                return str(p)
    raise FileNotFoundError("找不到 java.exe（先跑 jdk.install('21')）")


def opsin_batch(names: list[str], cache: dict[str, str | None]) -> dict[str, str | None]:
    """批量解析 IUPAC 名 → SMILES。带缓存，重跑不重复调用 Java。

    ## 为什么用 -o smi 批量模式

    逐条起 Java 进程每次约 1.5 秒，507 个名字要 13 分钟。
    OPSIN CLI 支持从 stdin 批量读（每行一个名字，输出对应 SMILES），
    一次进程即可，实测 507 个约 40 秒。
    """
    todo = [n for n in names if n not in cache]
    if not todo:
        return cache

    java = _java_exe()
    try:
        proc = subprocess.run(
            [java, "-jar", OPSIN_JAR, "-o", "smi"],
            input="\n".join(todo) + "\n",
            capture_output=True, text=True, timeout=1800,
            encoding="utf-8", errors="replace",
        )
    except subprocess.TimeoutExpired:
        print("OPSIN 超时")
        return cache

    lines = [ln.strip() for ln in (proc.stdout or "").splitlines() if ln.strip()]
    # OPSIN 批量模式：成功输出 SMILES，失败输出
    #   "xxx is unparsable due to the following being uninterpretable: ..."
    # 也可能有 "Enter a chemical name to begin:" 之类的提示行，要过滤掉。
    # 关键：失败占 1 行，成功也占 1 行，所以可以逐行对齐。
    cleaned = []
    for ln in lines:
        if ln.startswith("Run the jar using") or ln.startswith("Enter a chemical"):
            continue
        if "is unparsable" in ln or "is not parseable" in ln:
            cleaned.append(None)
            continue
        cleaned.append(ln)

    for i, name in enumerate(todo):
        smi = cleaned[i] if i < len(cleaned) else None
        # 基本合法性：SMILES 必须以元素/括号/方括号开头
        if smi and not re.match(r"^[A-Za-z\[\*(]", smi):
            smi = None
        cache[name] = smi or None

    CACHE.write_text(json.dumps(cache, ensure_ascii=False, indent=0), encoding="utf-8")
    return cache


def smiles_to_inchikey(smi: str) -> tuple[str, str]:
    """SMILES → (canonical_smiles, inchikey)。失败返回 ('','')。"""
    try:
        from rdkit import Chem
        from rdkit.Chem.inchi import MolToInchiKey
    except ImportError:
        return "", ""
    try:
        m = Chem.MolFromSmiles(smi)
        if m is None:
            return "", ""
        can = Chem.MolToSmiles(m)
        try:
            ik = MolToInchiKey(m) or ""
        except Exception:  # noqa: BLE001
            ik = ""
        return can, ik
    except Exception:  # noqa: BLE001
        return "", ""


def _is_iupac_like(name: str) -> bool:
    """判断名字是否值得送 OPSIN 解析。

    ## 为什么必须过滤

    OPSIN 对**任何**输入都会尽力凑一个结构出来，对非 IUPAC 名会瞎猜：

        实测错误案例：
        "PEDOT:PSS"  → MW 363.4 的小分子（实际是导电聚合物）
        "Co-SAM"     → MW 267.1 的小分子（实际是泛指词）
        "3PATAT-C3"  → MW 201.0（实际是文献代号，分子量应 ~500）

    这些结构完全错误，比不解析更糟——会把假结构带进下游计算。

    ## 判据（满足任一即送）

    ① 含 IUPAC 特征词：acid / yl / phosphon / carbazol / amine / benzene 等
    ② 长度 ≥ 25 字符（真 IUPAC 名都很长）
    ③ 含括号基团（(2-(...)) 这种）
    ④ 含明确化学后缀（-ic acid, -ate, -ide, -amine, -ol, -one）

    ## 排除

    - 全是简写（4PADCB / CbzPh / V1036）
    - 含聚合物词（poly / PEDOT / PTAA）
    - 泛指词（Co-SAM / SAM / control）
    - 含冒号（PEDOT:PSS 这类复合物写法）
    """
    s = str(name).strip()
    if not s or len(s) < 3:
        return False

    # 排除：聚合物 / 泛指 / 复合物
    if re.search(r"\bpoly|PEDOT|PTAA|fullerene|PCBM|\bco-?sam\b|"
                 r"^(sam|sams|control|target|reference|ref|blank|bare)$|:",
                 s, re.I):
        return False

    # ① IUPAC 特征词
    if re.search(r"\b(acid|acidic|ester|amine|amide|benzene|phenyl|carbazol|"
                 r"phosphon|carboxyl|sulfon|silane|thiol|ammonium|iodide|"
                 r"bromide|chloride|oxide|naphth|fluoren|spiro|"
                 r"methoxy|dimethyl|diphenyl|triphenyl)\b", s, re.I):
        return True

    # ② 长名（真 IUPAC 一般 >25 字符）
    if len(s) >= 25:
        return True

    # ③ 含括号 + 位置数字（"4-(7H-..." 这种）
    if re.search(r"\d", s) and ("(" in s or "-" in s) and len(s) >= 20:
        return True

    # ④ 化学后缀
    if re.search(r"-(ic|ous)\s+acid$|-(ate|ide|amine|ol|one|aldehyde)$", s, re.I):
        return True

    return False


def _name_similar(a: str, b: str) -> bool:
    na, nb = normalize_name(a), normalize_name(b)
    if not na or not nb:
        return False
    if na in nb or nb in na:
        return True
    sa, sb = set(na), set(nb)
    return len(sa & sb) / len(sa | sb) > 0.7


def main() -> int:
    src = DB / "sams_molecules_full.xlsx"
    print(f"输入: {src}")
    xl = pd.ExcelFile(src)
    mol = xl.parse("molecules").copy()
    comp = xl.parse("components").copy()
    print(f"分子 {len(mol)} | 有 SMILES {mol['smiles_canonical'].notna().sum()}")

    # ── ① 挑出需要 OPSIN 的名字 ──
    # ⚠️ name_primary 可能有 NaN（float），必须先转 str 再过滤，
    #    否则 "\n".join(list) 会报 TypeError: expected str instance, float found
    need = []
    for v in mol.loc[mol["smiles_canonical"].isna(), "name_primary"]:
        s = str(v).strip()
        if s and s.lower() not in ("nan", "none") and _is_iupac_like(s):
            need.append(s)
    need = list(dict.fromkeys(need))
    print(f"待 OPSIN 解析: {len(need)}（已过滤非 IUPAC 名）")

    cache: dict = {}
    if CACHE.exists():
        try:
            cache = json.loads(CACHE.read_text(encoding="utf-8"))
            print(f"  缓存命中 {sum(1 for n in need if n in cache)}")
        except Exception:  # noqa: BLE001
            cache = {}

    cache = opsin_batch(need, cache)
    ok = sum(1 for n in need if cache.get(n))
    print(f"OPSIN 成功: {ok}/{len(need)}")

    # ── ② 回填 SMILES + InChIKey ──
    opsin_hit = 0
    for i in mol.index:
        if pd.notna(mol.at[i, "smiles_canonical"]):
            continue
        name = str(mol.at[i, "name_primary"])
        smi = cache.get(name)
        if not smi:
            continue
        can, ik = smiles_to_inchikey(smi)
        if not can:
            continue
        mol.at[i, "smiles_canonical"] = can
        mol.at[i, "inchi_key"] = ik
        mol.at[i, "smiles_source"] = "opsin_iupac"
        mol.at[i, "smiles_issue"] = ""
        opsin_hit += 1

    print(f"回填 SMILES: {opsin_hit} 个")
    print(f"现在有 SMILES: {mol['smiles_canonical'].notna().sum()}")

    # ── ③ InChIKey 归并 ──
    mol["_orig_key"] = mol["molecule_key"]
    mol["_ik"] = mol["inchi_key"].fillna("").astype(str).str.strip()
    mol["_ik"] = mol["_ik"].where(mol["_ik"].str.len() > 10, "")
    mol["_ik_skel"] = mol["_ik"].apply(lambda s: s.split("-")[0] if s else "")
    mol["_norm"] = mol["name_primary"].apply(lambda s: normalize_name(str(s)))

    def gk(r, idx):
        if r["_ik"]:
            return f"IK:{r['_ik']}"
        if r["_norm"]:
            return f"NM:{r['_norm']}"
        return f"ID:{idx}"

    mol["_gk"] = [gk(r, i) for i, (_, r) in enumerate(mol.iterrows())]

    # 同名但只有一个有 IK 的，把无 IK 的并过去
    nm2ik = {}
    for _, r in mol.iterrows():
        if r["_ik"]:
            nm2ik.setdefault(f"NM:{r['_norm']}", f"IK:{r['_ik']}")
    for i in mol.index:
        if mol.at[i, "_gk"] in nm2ik:
            mol.at[i, "_gk"] = nm2ik[mol.at[i, "_gk"]]

    # 骨架段二次合并（要求名字也像）
    skel: dict[str, list[str]] = {}
    for _, r in mol.iterrows():
        if r["_ik_skel"]:
            skel.setdefault(r["_ik_skel"], []).append(r["_gk"])
    remap: dict[str, str] = {}
    for s, gks in skel.items():
        uniq = sorted(set(gks))
        if len(uniq) <= 1:
            continue
        reps = {g: str(mol.loc[mol["_gk"] == g, "name_primary"].iloc[0])
                for g in uniq if len(mol.loc[mol["_gk"] == g])}
        base = uniq[0]
        for g in uniq[1:]:
            if base in reps and g in reps and _name_similar(reps[base], reps[g]):
                remap[g] = base
    for i in mol.index:
        if mol.at[i, "_gk"] in remap:
            mol.at[i, "_gk"] = remap[mol.at[i, "_gk"]]

    # ── ④ 选代表 + 建新表 ──
    rows, logs, keymap = [], [], {}
    for gk, g in mol.groupby("_gk", sort=False):
        g = g.assign(_h=g["smiles_canonical"].notna().astype(int),
                     _nd=g["n_devices"].fillna(0),
                     _nl=g["name_primary"].astype(str).str.len())
        g = g.sort_values(["_h", "_nd", "_nl"], ascending=[False, False, True])
        best = g.iloc[0]
        new_key = str(best["molecule_key"])
        for _, r in g.iterrows():
            keymap[str(r["_orig_key"])] = new_key

        names_all = []
        for v in g["names_all"].dropna():
            names_all.extend([x.strip() for x in str(v).split("|") if x.strip()])
        names_all = list(dict.fromkeys(names_all))

        method = ("inchikey" if best["_ik"] else
                  "skeleton" if remap.get(gk) else "name")
        rows.append({
            "molecule_key": new_key,
            "name_primary": best["name_primary"],
            "names_all": " | ".join(names_all),
            "smiles_canonical": best["smiles_canonical"],
            "inchi_key": best["inchi_key"],
            "anchor": best["anchor"],
            "backbone": best["backbone"],
            "n_devices": g["n_devices"].fillna(0).sum(),
            "n_papers": g["n_papers"].max(),
            "n_as_main": g["n_as_main"].fillna(0).sum(),
            "n_as_co_adsorbent": g["n_as_co_adsorbent"].fillna(0).sum(),
            "dev_pce_best": g["dev_pce_best"].max(),
            "dev_pce_median": g["dev_pce_median"].median(),
            "n_merged": len(g),
            "merge_method": method,
            "smiles_source": best.get("smiles_source"),
        })
        if len(g) > 1:
            logs.append({"merged_key": new_key, "kept_name": best["name_primary"],
                         "n_merged": len(g), "inchi_key": best["_ik"],
                         "all_names": " || ".join(str(x) for x in g["name_primary"])})

    out_mol = pd.DataFrame(rows)
    out_log = pd.DataFrame(logs).sort_values("n_merged", ascending=False) \
        if logs else pd.DataFrame()

    comp2 = comp.copy()
    comp2["molecule_key"] = comp2["molecule_key"].map(lambda k: keymap.get(str(k), str(k)))
    b4 = len(comp2)
    comp2 = comp2.drop_duplicates(subset=["device_id", "molecule_key", "role"], keep="first")

    fails = pd.DataFrame([{"name": n} for n in need if not cache.get(n)])

    out = DB / "SAMs_final.xlsx"
    with pd.ExcelWriter(out, engine="openpyxl") as xw:
        out_mol.sort_values("n_devices", ascending=False).to_excel(
            xw, sheet_name="SAMs", index=False)
        comp2.to_excel(xw, sheet_name="components", index=False)
        if len(out_log):
            out_log.to_excel(xw, sheet_name="merge_log", index=False)
        fails.to_excel(xw, sheet_name="opsin_fail", index=False)

    print("\n" + "=" * 58)
    print(f"★ 最终分子数: {len(out_mol)}（原 {len(mol)}）")
    print(f"  有 SMILES: {out_mol['smiles_canonical'].notna().sum()}")
    print(f"  有器件: {(out_mol['n_devices']>0).sum()}")
    print(f"  器件总数: {out_mol['n_devices'].sum():.0f}")
    print(f"  merge_method: {out_mol['merge_method'].value_counts().to_dict()}")
    print(f"  components: {b4} → {len(comp2)}")
    print(f"  OPSIN 失败: {len(fails)}")
    print(f"\n输出: {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

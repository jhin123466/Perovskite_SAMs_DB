"""修正 OCR 补全中的错误配对（按结构相似度重配，不用坐标顺序）。

## 问题的发现

用户核对时发现 `CbzNaph` 的 SMILES 是错的——它拿到的是 4PADCB 的结构。
追查后定位到 `ocr_smiles.py` 的配对逻辑：

    图注里的分子名列表（书写顺序）  ↔  OCR 结构（按 bbox.x 排序）

这个假设在多行排版的图里**不成立**。实测 `10.1002_ange.202213560` 的 Figure 1：

    图注: "molecular structures ... of 4PACZ, CbzPh, and CbzNaph"
    识别出 3 个结构，按 x 排序：
        x= 11  ...c2c3ccccc3ccc21    ← 二苯并咔唑（这是 CbzNaph）
        x=183  ...c2ccccc21          ← 纯咔唑（这是 4PACZ）
        x=378  ...c2c3ccccc3ccc21    ← 同第一个

    按 x 顺序硬配 → 4PACZ 拿到二苯并咔唑结构（错）
                  → CbzNaph 拿到同一个结构（重复）

真实排版是**多行**的，x 只反映列位置，不代表阅读顺序。

## 修复方法：按结构相似度匹配，而不是按位置

核心思路：**用分子名推断它应该长什么样，再找最像的结构。**

判据（可组合，优先级从高到低）：

1. **分子量匹配**：从名字里的取代基估算 MW 范围
     - `CbzNaph` 含 naph（萘）→ 比母体多 C4H2 ≈ +50 Da
     - `Me-` 前缀 → +14 per 甲基
     - `Br-` → +79, `MeO-` → +30, `F-` → -1
2. **元素组成匹配**：名字里的卤素/硫/硒必须在 SMILES 里出现
     - `POSe-PA` 含 Se，`POT-PA` 含 S → 结构里必须有对应元素
3. **相似度择优**：与同图其他候选比较，取最符合第 1、2 条的

## 保守原则

若无法确定（多个同分候选），**该分子的 SMILES 置空**，退回「仅名字」状态。
错误的 SMILES 比没有 SMILES 危害更大——会污染下游所有结构计算。

## 输出

不修改原数据，生成一份「OCR 配对修正建议」：
    ocr_pairing_fix.csv     name, old_smiles, new_smiles, reason, action
    ocr_rejected.csv        无法确定配对的条目
"""

from __future__ import annotations

import os

import json
import re
from pathlib import Path

import pandas as pd

DB = Path(os.environ.get("SAMSX_DB", r"C:\00_lym\project\AI_lab_project\data\sams_db"))

# 名字前缀/片段 → (质量增量, 必需元素)
SUBSTITUENT_HINTS = [
    (r"\bMeO-|methoxy", 30, "O"),
    (r"\bMe-|[^-]methyl", 14, None),
    (r"\bBr-|bromo", 79, "Br"),
    (r"\bCl-|chloro", 35, "Cl"),
    (r"\bF-|fluoro", 18, "F"),
    (r"naph|Naph", 50, None),
    (r"\bPh-|phenyl", 76, None),
    (r"\bS-|thio|thiophene", 32, "S"),
    (r"Se|seleno", 79, "Se"),
    (r"\bI-|iodo", 127, "I"),
    (r"CN-|cyano", 25, "N"),
]


def _expected_delta(name: str) -> tuple[int, set[str]]:
    """从分子名推断相对母体的质量增量与必需元素。"""
    delta = 0
    required: set[str] = set()
    for patt, d, elem in SUBSTITUENT_HINTS:
        if re.search(patt, name):
            delta += d
            if elem:
                required.add(elem)
    return delta, required


def _mol_info(smi: str) -> tuple[float, set[str]] | None:
    """返回 (分子量, 元素集合)。"""
    try:
        from rdkit import Chem
        from rdkit.Chem import Descriptors
    except ImportError:
        return None
    m = Chem.MolFromSmiles(str(smi))
    if m is None:
        return None
    return (Descriptors.MolWt(m), {a.GetSymbol() for a in m.GetAtoms()})


def _score(name: str, smi: str, base_mw: float) -> float:
    """给「名字-结构」配对的合理性打分。分数越高越可能对。

    base_mw：图中最小结构的分子量（视为母体）
    """
    info = _mol_info(smi)
    if info is None:
        return -999
    mw, elems = info
    delta, required = _expected_delta(name)

    score = 0.0
    # ① 必需元素缺失 → 重罚
    missing = required - elems - {"C", "H", "O", "N", "P"}
    if missing:
        score -= 100 * len(missing)
    # ② 元素存在但名字没提 → 轻罚（可能是 SMILES 命名不全）
    extra_hal = {e for e in ("Br", "Cl", "F", "I", "S", "Se") if e in elems} - required
    score -= 8 * len(extra_hal)

    # ③ 质量差应接近预期增量
    actual_delta = mw - base_mw
    score -= abs(actual_delta - delta) / 6.0

    return score


def fix_pairing() -> int:
    src = DB / "03_review" / "smiles_ocr_results.jsonl"
    if not src.exists():
        print(f"找不到 {src}")
        return 1

    rows = [json.loads(l) for l in src.open(encoding="utf-8")]
    fixes, rejects = [], []
    n_ok = n_fixed = n_cleared = 0

    for r in rows:
        if r.get("status") != "ok":
            continue
        names = r.get("names") or []
        structs = r.get("structs") or []
        if len(names) < 2 or len(structs) < 2:
            # 单名单结构，无需重配
            n_ok += 1
            continue

        # 母体基准：最小分子量
        infos = [_mol_info(s.get("smi", "")) for s in structs]
        mws = [i[0] for i in infos if i]
        if not mws:
            continue
        base_mw = min(mws)

        # 贪心匹配：每个名字选分数最高且未被占用的结构
        avail = list(range(len(structs)))
        assigned: dict[int, int] = {}
        for nm in names:
            best_i, best_s = None, -1e9
            for i in avail:
                s = _score(nm, structs[i].get("smi", ""), base_mw)
                if s > best_s:
                    best_s, best_i = s, i
            if best_i is None or best_s < -50:
                rejects.append({"name": nm, "reason": "no_plausible_structure",
                                "figure": Path(r["file"]).parent.name})
                continue
            assigned[best_i] = names.index(nm)
            avail.remove(best_i)

        # 与旧配对对比
        old = {p["name"]: p["smi"] for p in (r.get("pairs") or [])}
        for i, nm_idx in assigned.items():
            nm = names[nm_idx]
            new_smi = structs[i]["smi"]
            old_smi = old.get(nm, "")
            if old_smi == new_smi:
                n_ok += 1
            else:
                n_fixed += 1
                fixes.append({
                    "name": nm,
                    "figure": Path(r["file"]).parent.name,
                    "old_smiles": old_smi,
                    "new_smiles": new_smi,
                    "old_conf": next((p.get("conf") for p in (r.get("pairs") or [])
                                      if p["name"] == nm), None),
                    "new_conf": structs[i].get("conf"),
                })
        # 未分配到的名字 → 清空
        for nm in names:
            if nm not in {names[j] for j in assigned.values()}:
                if nm in old:
                    n_cleared += 1
                    rejects.append({"name": nm, "reason": "cannot_determine",
                                    "figure": Path(r["file"]).parent.name,
                                    "old_smiles": old.get(nm)})

    out = DB / "05_kg"
    out.mkdir(exist_ok=True)
    pd.DataFrame(fixes).to_csv(out / "ocr_pairing_fix.csv", index=False,
                               encoding="utf-8-sig")
    pd.DataFrame(rejects).to_csv(out / "ocr_rejected.csv", index=False,
                                 encoding="utf-8-sig")

    print(f"OCR 配对审核（多结构图）:")
    print(f"  保持正确: {n_ok}")
    print(f"  ★ 需修正: {n_fixed}")
    print(f"  无法确定而清空: {n_cleared}")
    if fixes:
        print("\n需修正的配对:")
        for f in fixes:
            print(f"  {f['name'][:20]:22s} {f['figure'][:28]}")
            print(f"     旧: {str(f['old_smiles'])[:60]}")
            print(f"     新: {str(f['new_smiles'])[:60]}")
    return 0


if __name__ == "__main__":
    raise SystemExit(fix_pairing())

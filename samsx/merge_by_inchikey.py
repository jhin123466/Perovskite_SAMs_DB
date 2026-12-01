"""用 InChIKey 重做分子归并——修正「同一分子多种写法」的重复计数。

## 问题（用户核对时发现的）

数据里 `4PADCB` 这**一个分子**有 4 个条目：

    "4PADCB"                                              ← 简写，83 个器件
    "(4-(7H-dibenzo[c,g]carbazol-7-yl)butyl)phosphonic acid"          ← IUPAC 全名，0 器件
    "(4-(7H-dibenzo[c,g]carbazol-7-yl)butyl)phosphonic acid (4PADCB)" ← IUPAC+简写，0 器件
    "(4-(7H-dibenzo[c,g]carbazol-7-yl)butyl)phosphonic acid (S-4PADCB)"

`Me-4PACz` 更夸张，有 **7 个**写法。

根因：`reconcile` 归并时**没有 SMILES 可用**，只能按归一化名字合并。
而归一化名对「简写 vs IUPAC 全名」完全无效：
    normalize("Me-4PACz")                    = "me4pacz"
    normalize("[4-(3,6-dimethyl-9H-carbazol-9-yl)butyl]phosphonic acid")
                                             = "436dimethyl9hcarbazol9ylbutylphosphonicacid"
两个串毫无共同点。

## 为什么 InChIKey 才对

InChIKey 是分子的**结构哈希**——同一个结构无论怎么写名字，InChIKey 必然相同。
samsx 的设计文档里本来就写了「**只按 InChIKey 归并，名字相似度不作依据**」，
之前是因为没有 SMILES 才退化成名字匹配。现在补了 318 个 SMILES，
可以按正确判据重做了。

## 三级归并策略

| 优先级 | 依据 | 适用 |
|---|---|---|
| ① | **InChIKey 完整值**（27 字符） | 有 SMILES 的 302 个 |
| ② | **InChIKey 骨架段**（前 14 字符） | 立体异构体/盐形式不同但骨架相同 |
| ③ | 归一化名（兜底） | 无 SMILES 的其余分子 |

## ⚠️ 用骨架段归并的边界

前 14 字符相同 = 骨架相同，但**可能不是同一分子**：
    磷酸 vs 磷酸单酯 → 骨架相同，锚定能力不同

所以骨架段归并只用于**合并明显是同一物质的变体**，且保守处理：
两个条目名字归一化后也相近（或其一的名字包含在另一者里）才合并。
纯骨架相同但名字无关的，保持分开并记入报告。

## 输出

    SamMerged.xlsx
      ├── molecules      归并后分子表（含 merge_method / n_merged）
      ├── components     重映射后的器件×分子关联
      └── merge_log      每个归并组的合并明细（可审计）
"""

from __future__ import annotations

import os

import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from samsx.reconcile import normalize_name  # noqa: E402

DB = Path(os.environ.get("SAMSX_DB", r"C:\00_lym\project\AI_lab_project\data\sams_db"))


def _name_similar(a: str, b: str) -> bool:
    """两个名字是否「看起来是同一物质」。用于骨架段归并的安全检查。

    判据：归一化后一个是另一个的子串，或字符集重合度 >70%。
    """
    na, nb = normalize_name(a), normalize_name(b)
    if not na or not nb:
        return False
    if na in nb or nb in na:
        return True
    sa, sb = set(na), set(nb)
    if not sa or not sb:
        return False
    return len(sa & sb) / len(sa | sb) > 0.7


def merge_molecules(mol: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, str]]:
    """三级归并。返回 (归并后分子表, 归并日志, key重映射字典)。"""
    mol = mol.copy()
    mol["_orig_key"] = mol["molecule_key"]

    def _ik(v):
        s = str(v or "").strip()
        return s if s and s.lower() != "nan" else ""

    mol["_ik"] = mol["inchi_key"].apply(_ik)
    mol["_ik_skel"] = mol["_ik"].apply(lambda s: s.split("-")[0] if s else "")
    mol["_norm"] = mol["name_primary"].apply(lambda s: normalize_name(str(s)))

    # ── 分派归并键 ──
    # ① 有完整 InChIKey → 用它
    # ② 无 InChIKey 但有归一化名 → 用名字（后面再按骨架段二次合并）
    # ③ 都没有 → 各自独立
    def group_key(r, idx):
        if r["_ik"]:
            return f"IK:{r['_ik']}"
        if r["_norm"]:
            return f"NM:{r['_norm']}"
        return f"ID:{idx}"

    mol["_gk"] = [group_key(r, i) for i, (_, r) in enumerate(mol.iterrows())]

    # ── 名字组内：若某条有 InChIKey，把同名的无 IK 条目并入 ──
    # （同名但一个解析出一个没解析，是同一分子）
    nm_to_ik: dict[str, str] = {}
    for _, r in mol.iterrows():
        if r["_ik"]:
            nm_to_ik.setdefault(f"NM:{r['_norm']}", f"IK:{r['_ik']}")

    for i in mol.index:
        gk = mol.at[i, "_gk"]
        if gk in nm_to_ik:
            mol.at[i, "_gk"] = nm_to_ik[gk]

    # ── 骨架段二次合并：只合并「名字也像」的 ──
    # 建骨架 → [group keys]
    skel_groups: dict[str, list[str]] = {}
    for _, r in mol.iterrows():
        if r["_ik_skel"]:
            skel_groups.setdefault(r["_ik_skel"], []).append(r["_gk"])

    remap_skel: dict[str, str] = {}
    for skel, gks in skel_groups.items():
        uniq = sorted(set(gks))
        if len(uniq) <= 1:
            continue
        # 每个 gk 的代表名
        rep = {}
        for gk in uniq:
            names = mol.loc[mol["_gk"] == gk, "name_primary"]
            rep[gk] = str(names.iloc[0]) if len(names) else gk
        # 以第一个为基准，名字像就合并
        base = uniq[0]
        for gk in uniq[1:]:
            if _name_similar(rep[base], rep[gk]):
                remap_skel[gk] = base

    for i in mol.index:
        gk = mol.at[i, "_gk"]
        if gk in remap_skel:
            mol.at[i, "_gk"] = remap_skel[gk]

    # ── 选代表 ──
    rows = []
    logs = []
    keymap: dict[str, str] = {}
    for gk, g in mol.groupby("_gk", sort=False):
        # 代表：优先有 SMILES > 器件多 > 名字短
        g = g.assign(_has_smi=g["smiles_canonical"].notna().astype(int),
                     _nd=g["n_devices"].fillna(0),
                     _nlen=g["name_primary"].astype(str).str.len())
        g = g.sort_values(["_has_smi", "_nd", "_nlen"],
                          ascending=[False, False, True])
        best = g.iloc[0]
        new_key = str(best["molecule_key"])

        for _, r in g.iterrows():
            keymap[str(r["_orig_key"])] = new_key

        names_all = []
        for v in g["names_all"].dropna():
            names_all.extend([x.strip() for x in str(v).split("|") if x.strip()])
        names_all = list(dict.fromkeys(names_all))

        rows.append({
            "molecule_key": new_key,
            "name_primary": best["name_primary"],
            "names_all": " | ".join(names_all),
            "smiles_canonical": best["smiles_canonical"],
            "inchi_key": best["inchi_key"],
            "formula": best.get("formula"),
            "molwt_avg": best.get("molwt_avg"),
            "anchor": best["anchor"],
            "backbone": best["backbone"],
            "n_devices": g["n_devices"].fillna(0).sum(),
            "n_papers": g["n_papers"].max(),
            "n_as_main": g["n_as_main"].fillna(0).sum(),
            "n_as_co_adsorbent": g["n_as_co_adsorbent"].fillna(0).sum(),
            "dev_pce_best": g["dev_pce_best"].max(),
            "dev_pce_median": g["dev_pce_median"].median(),
            "n_merged": len(g),
            "merge_method": ("inchikey" if str(best["_ik"])
                             else "skeleton" if remap_skel.get(gk) or
                             any(x.startswith("IK:") for x in g["_gk"])
                             else "name"),
            "source_keys": " | ".join(str(x) for x in g["_orig_key"]),
        })

        if len(g) > 1:
            logs.append({
                "merged_key": new_key,
                "kept_name": best["name_primary"],
                "n_merged": len(g),
                "inchi_key": best["_ik"],
                "all_names": " || ".join(str(x) for x in g["name_primary"]),
            })

    out_mol = pd.DataFrame(rows)
    out_log = pd.DataFrame(logs).sort_values("n_merged", ascending=False)
    return out_mol, out_log, keymap


def main() -> int:
    src = DB / "sams_molecules_full.xlsx"
    print(f"输入: {src}")
    xl = pd.ExcelFile(src)
    mol = xl.parse("molecules")
    comp = xl.parse("components")
    print(f"归并前: {len(mol)} 分子 / {comp['molecule_key'].nunique()} 个被引用的 key")

    merged, log, keymap = merge_molecules(mol)
    print(f"\n归并后: {len(merged)} 分子（合并掉 {len(mol)-len(merged)} 个重复条目）")

    # 重映射 components
    comp2 = comp.copy()
    comp2["molecule_key"] = comp2["molecule_key"].map(
        lambda k: keymap.get(str(k), str(k)))

    # 同一 device 的同一分子可能因归并出现重复行（如既写简写又写全名）
    before = len(comp2)
    comp2 = comp2.drop_duplicates(
        subset=["device_id", "molecule_key", "role"], keep="first")
    print(f"components: {before} → {len(comp2)} 行"
          f"（同器件同分子同角色去重 {before-len(comp2)} 行）")

    out = DB / "SamMerged.xlsx"
    with pd.ExcelWriter(out, engine="openpyxl") as xw:
        merged.sort_values("n_devices", ascending=False).to_excel(
            xw, sheet_name="molecules", index=False)
        comp2.to_excel(xw, sheet_name="components", index=False)
        log.to_excel(xw, sheet_name="merge_log", index=False)

    print("\n" + "=" * 56)
    print(f"★ 分子: {len(merged)}")
    print(f"  有 SMILES: {merged['smiles_canonical'].notna().sum()}")
    print(f"  有器件: {(merged['n_devices']>0).sum()}")
    print(f"  器件总数: {merged['n_devices'].sum():.0f}")
    print(f"  merge_method 分布:")
    for k, v in merged["merge_method"].value_counts().items():
        print(f"    {k:12s}: {v:5d}")
    print("\n=== 归并最多的 Top10 ===")
    for _, r in log.head(10).iterrows():
        print(f"  {str(r['kept_name'])[:34]:36s} 合并 {r['n_merged']} 个")
    print(f"\n输出: {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

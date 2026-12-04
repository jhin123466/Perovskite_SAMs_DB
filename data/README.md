# data/ —— 发布数据

| 文件 | 内容 |
|---|---|
| `sams269_master.csv` | ★ 主表，2,696 行 × 30 列，一行 = 一个分子 × 一个器件 |
| `sams269_molecules.csv` | ★ 分子聚合表，269 行 × 24 列，含 RDKit 描述符 |
| `sams_full_master.csv` | 全量主表 3,909 行（含无结构的代号分子，供追溯） |
| `release_manifest.json` | 口径与数字，自动生成，用来核对上面三张表 |
| `kg/` | 知识图谱：5 类节点 + 5 类边的 CSV、`graph.graphml`、`kg_stats.md` |
| `reports/` | 图分析（`communities.csv` `hubs.csv` `node_metrics.csv`）、剔除日志、光照修正日志 |

字段字典：[`docs/schema.md`](../docs/schema.md)。

**溯源**：`doi` 列给出原文 DOI；`paper_id` + `evidence_quote` 联合可定位到具体语句。
`quote_verified` 为真表示该条引文已模糊匹配回原文（发布子集 100% 通过）。

## 「269」是什么意思

全量主表有 **606 个分子名**，其中相当一部分是文献代号（`SAM-X`、`HTM-2`），
查不到结构、无法参与结构—性能建模。269 是**有结构**的那部分：

```
sams_full_master      3,909 行 / 606 分子名
   │ 只留 smiles 非空 → 2,696 行
   │ 补算 71 行缺失的 InChIKey（与抽取时同一算法）
   │ 按 InChIKey 归并同一结构的多种写法
   ▼
269 结构 / 277 名字 / 2,551 器件 / 359 论文 / 2,696 记录
```

同一分子常有多个名字（`Me-4PACz` 与它的 IUPAC 全名是同一结构），
归并后**以 InChIKey 为主键**，名字只作为属性保留。
269 个结构覆盖全量主表 **69% 的记录**。

## 四个必须知道的口径

1. **`role` 是「分子 × 器件」的属性，不是分子的属性。**
   同一分子在纯器件里是 `main_SAM`，在复合器件里可能是 `co_adsorbent`（如甘氨酸）。
   器件性能只存一份，复合器件的主 SAM 与共吸附剂看到的是同一份 PCE。
2. **`light_condition` 必须过滤。** 室内光（`indoor_led`）中位 PCE 39%、
   叠层（`tandem`）29%、标准光照 20%，混在一起统计会被室内光拉高。
3. **表里有组件（mini-module）数据。** 34 条记录 Voc > 3 V（最高 21.7 V），
   是串联组件而非错误。做**单电池**统计时加 `voc <= 3` 或 `area <= 1`。
4. **不是所有条目都是 SAM。** 2,195 条锚定基团为膦酸、169 条为羧酸（合计 88%），
   其余锚定基团未知或含硫/硅烷/磺酸；`role` 里还有 106 条 `interlayer`、
   36 条 `additive`、21 条 `passivation`。做「SAM 分子」统计时同时限定 `anchor` 与 `role`。

## 已知局限

结构覆盖率、字段完整率、长尾分布等局限见 [`docs/方法学.md`](../docs/方法学.md) §六。

## 重新生成

```bash
python scripts/make_release_subset.py --master data/sams_full_master.csv --out data/
```

用仓库里的 `sams_full_master.csv` 重跑，产出与现有三个文件逐字节一致。

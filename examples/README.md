# examples/ —— 上手

```bash
python examples/quickstart.py
```

只依赖 `data/` 与 `requirements.txt`，不需要语料、不需要 API key。
脚本依次演示：读主表 → 按口径过滤 → 分子排名 → 复合 SAM 组合对比
→ 结构描述符 → 溯源到原文引文。

## 现成结论（已过滤光照 + `pce_valid`，即脚本输出）

分子排名（按器件数）：

| 分子 | 器件数 | 最高 PCE | 中位 PCE |
|---|---|---|---|
| Me-4PACz | 446 | 32.77 | 23.10 |
| 2PACz | 307 | 32.60 | 20.05 |
| MeO-2PACz | 271 | 28.80 | 22.46 |
| 4PACz | 137 | 28.59 | 20.77 |
| 4PADCB | 74 | 27.01 | 22.20 |

复合体系（标准光照，器件数 ≥ 2）：

| 组合 | 器件数 | 中位 PCE |
|---|---|---|
| GSH + Me-4PACz | 3 | 25.55 |
| ABT + Me-4PACz | 4 | 25.38 |
| Me-4PACz + TDCA | 5 | 25.36 |
| 2PACz + 3-UA | 6 | 25.07 |
| FBA + Me-4PACz | 6 | 24.84 |

对照：纯 Me-4PACz 中位 23.10%。

四个必须知道的过滤口径见 [`data/README.md`](../data/README.md)。

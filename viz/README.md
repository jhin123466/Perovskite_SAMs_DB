# viz/ —— 知识图谱可视化产物

| 文件 | 内容 | 怎么看 |
|---|---|---|
| `kg_interactive.html` | 269 个分子 + 1,867 条相似度边，ECharts 渲染，坐标预先算好 | 浏览器打开；搜索、悬停、点节点高亮邻居 |
| `kg_data.js` | 同一份图的数据层（`window.KG_DATA`），可单独复用 | — |
| `kg_network_300dpi.png` | 同一张图的出版级位图 | 直接放报告 |
| `kg_network.pdf` | 矢量版，放大不糊 | 投稿 |
| `viz_notes.md` | 上面几个文件怎么读（每次重生成时由代码写出） | — |

图的语义：**节点 = 分子（InChIKey 去重），边 = Morgan 指纹 Tanimoto ≥ 0.5，
颜色 = Louvain 社区，大小 = 器件数。**

## 重新生成

```bash
python -m samsx.cli viz --kg data/kg --analysis data/reports --out viz
```

`--only static|interactive|pyvis` 只要其中一种。`pyvis` 会额外产出
`graph_molecules.html` 与 `graph_mol_device.html`（分子-器件二分图），
并在本目录落一个 `lib/`（vis.js 本地资源，已 gitignore）。

Gephi 版本（带布局的 GEXF + CSV 导入包）用 `python -m samsx.cli gephi`，
出图参数见 [`docs/gephi_guide.md`](../docs/gephi_guide.md)。

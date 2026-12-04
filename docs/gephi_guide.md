# Gephi 导入与出图指南

> 产物：`python -m samsx.cli gephi` → `kg_families.gexf`（带布局，推荐）
> 与 `A_molecular_families/`、`B_molecule_device/`、`C_full_multilayer/` 三个 CSV 导入包。
>
> **只想快速看图**：直接双击 `kg_families.gexf`，坐标、颜色、大小、标签都已设好，
> 不用跑布局。下面是「想自己调参」时才需要的步骤。

---

## 一、安装

下载 **Gephi 0.10.1**（稳定版）：https://gephi.org/users/download/

Windows 装完双击 `Gephi.exe`。首次启动会问 JVM 内存，**设为 2048 MB**。

---

## 二、导入数据

### 2.1 GEXF（最省事）

`文件 → 打开` → 选 `kg_families.gexf` → 完成。图已经排好，
直接进第三节调外观即可。

### 2.2 CSV 导入包

1. `文件 → 导入电子表格` → 选 `A_molecular_families/nodes.csv`
2. 导入设置：
   - **分隔符**：Comma
   - **导入为**：`节点表`（Nodes table）← 必须选这个
   - **字符集**：UTF-8
3. 「下一步」里核对列类型：
   `Id` 为 **String**；`N_devices` / `N_papers` 为 Integer；
   `PCE_best` / `PCE_median` / `MW` / `LogP` 为 Double；其余默认 → 「完成」
4. 弹出「是否现在导入边表」→ **是** → 选 `A_molecular_families/edges.csv`
   - **导入为**：`边表`（Edges table）
   - `Source` / `Target` 为 String，`Weight` 为 Double，`Type` 会自动识别为 Undirected

> ⚠️ 中文乱码：改用同目录的 `nodes_gbk.csv` / `edges_gbk.csv`，字符集选 GB18030。

---

## 三、布局（CSV 包才需要；GEXF 已排好）

### 主布局：ForceAtlas2

`左下角布局面板 → ForceAtlas2`：

| 参数 | 值 | 作用 |
|---|---|---|
| **Scaling（缩放）** | **25** | 节点间距。太小挤一起，太大散开 |
| **Stronger Gravity** | 勾选 | 防止孤立节点飞出 |
| **Gravity（重力）** | **1.5** | 拉回中心 |
| **Attraction Distribution** | 勾选 | 大节点吸引更多连接 |
| **Adjust by Sizes** | 勾选 | 大节点间距更大 |
| **LinLog mode** | **勾选** | **关键**：让社区分得更开 |
| **Prevent Overlap** | 勾选 | 防重叠 |
| **Dissuade Hubs** | **不勾**（hub 是特征，不该抑制） | |
| **Edge Weight Influence** | **0.2** | 相似度对布局影响别太大 |

点「运行」→ 1000–2000 次迭代（约 20–40 秒）→「停止」。
稳定后再跑一次 `布局 → Nooverlap`（默认参数，约 100 次）。

---

## 四、外观（Appearance 面板，左上角）

### 4.1 节点颜色 = 家族

`Appearance → 节点 → 颜色 → 分区（Partition）` → 选 `Community` → 「应用」

想用与仓库一致的配色，点「调色板」图标粘贴这 20 色（每行一个）：

```
#4E79A7
#F28E2B
#E15759
#76B7B2
#59A14F
#EDC948
#B07AA1
#FF9DA7
#9C755F
#BAB0AC
#8CD17D
#86BCB6
#D4A6C8
#FFBE7D
#499894
#F1CE63
#A0CBE8
#B6992D
#D37295
#79706E
```

### 4.2 节点大小 = 器件数

`Appearance → 节点 → 大小 → 排序（Ranking）` → `N_devices`，
最小 **8**，最大 **60** → 应用

### 4.3 边粗细 = 相似度

`Appearance → 边 → 大小 → 排序` → `Weight`，最小 **0.2**，最大 **3** → 应用

### 4.4 边颜色

`Appearance → 边 → 颜色 → 分区` → `Type` → 全部灰色（#cccccc）

---

## 五、标签（只给大分子显示，避免糊成一团）

1. 底部工具栏点 **T** 图标
2. `概览 → 显示节点标签`
3. 只标大节点：`过滤（Filters）→ 属性 → 范围` 选 `N_devices ≥ 20`，
   只对筛选结果开标签

---

## 六、导出

| 用途 | 路径 | 设置 |
|---|---|---|
| 位图（报告） | `预览 → 导出 → PNG` | 宽度 **3000 px**，需要透明底就勾上 |
| 矢量（投稿） | `预览 → 导出 → PDF / SVG` | 分辨率 1.0（矢量本身无损） |
| 工程（以后再改） | `文件 → 保存` | 存 `.gephi`，保留布局和样式 |

---

## 七、三种出图风格

### 风格 1：标准家族图（推荐主图）

ForceAtlas2：Scaling 25，LinLog ✅；节点色 = `Community`，大小 = `N_devices`；
边灰色、透明度 15%、粗细 0.2–3；只标 `N_devices ≥ 20` 的分子名；白底无边框。

### 风格 2：时间演化（按论文数）

节点色 = `N_papers`（连续色阶 蓝→红），大小 = `N_devices`。
能看出哪些分子是"老牌"（多篇论文验证）vs"新秀"（单篇）。

### 风格 3：性能热图

节点色 = `PCE_best`（`Appearance → 颜色 → 排序`，调色板选 RdYlGn 或 Blues），
大小 = `N_devices`。能看出哪个家族性能高。

---

## 八、常见问题

| 现象 | 原因 | 解法 |
|---|---|---|
| 导入时列类型全是 String | Gephi 没识别成数值 | 手动改成 Double / Integer |
| 图是一团球 | 没勾 LinLog | 勾上 `LinLog mode` 重跑 |
| 孤立节点飞很远 | 重力太小 | Gravity 调到 2.0–3.0 |
| 中文乱码 | 编码问题 | 用 `_gbk.csv` |
| 边太密看不清 | 边太多 | 过滤 `Weight ≥ 0.6` 只留强边 |
| 导出 PDF 太大 | 节点是位图 | 用 SVG，或在预览里降级 |

---

## 九、包 B 和包 C

### 包 B（分子-器件二分图）

看哪些器件共享同一批分子（复合 SAM 的共现关系）。节点表有 `Node_type` 列
（`Molecule` / `Device`）：节点色按 `Node_type` 分区（分子红、器件蓝），
布局用 **Fruchterman Reingold** 或 **OpenORD**（比 ForceAtlas2 更适合二分图），
器件节点设小（4–6 px）、分子节点设大（8–60 px）。
2,820 节点较密，建议先过滤 `N_devices ≥ 10`。

### 包 C（完整多层图）

四类节点（分子 / 器件 / 论文 / 骨架 / 锚定）全貌。
5,700+ 节点，Gephi 会很慢，**不推荐日常使用**；只在需要说明"数据层次"时用，
且先过滤到子集。

---

## 十、懒得调参？

| 文件 | 说明 |
|---|---|
| `kg_network_300dpi.png` | matplotlib + ForceAtlas2，可直接用 |
| `kg_network.pdf` | 矢量版，投稿用 |
| `kg_interactive.html` | 交互式，浏览器打开 |
| `kg_families.gexf` | Gephi 打开即排好 |

Gephi 的价值在于**实时调参 + 尝试不同布局算法**。

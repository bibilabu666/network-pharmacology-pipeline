# network-pharmacology-pipeline

网络药理学分析流程的**方法学节选**（R）。公开一小部分流程骨架与统计处理代码，供代码审阅与方法学交流。

---

## 一、这个仓库是什么

作者维护着一套网络药理学 / 分子对接一体化分析流程（R + Shiny），覆盖「靶点表输入 → 基因标准化 → 交集 → PPI 网络 → GO/KEGG 富集 → GEO 外部验证 → 核心靶点评分 → 出图与数据冻结」的完整链路。

完整系统包含图形界面、离线数据库、对接与动力学模块，**均不在本仓库范围内**。这里只公开 5 个脚本、约 756 行 R 代码，用于说明流程组织方式与其中的统计处理原则。

## 二、目录结构

```
code/
├── 04_build_ppi_network.R            # PPI 网络构建与出图（阶段 4–5）
├── 05_go_kegg_enrichment.R           # GO / KEGG 富集与溯源（阶段 6）
├── 06_geo_validation.R               # GEO 差异表达验证（阶段 7）
└── functions/
    ├── utils_gene_symbol.R           # 符号清洗与统计量列名精确匹配
    └── utils_network_diagnostics.R   # 网络拓扑统计与零模型检验
```

## 三、方法学要点

### 1. 富集分析的背景敏感性与可复现溯源（`05_go_kegg_enrichment.R`）

富集结果高度依赖背景基因集的选择，这一点常被忽略。此处的处理是：

- 使用项目自定义背景时，**同时用默认注释库背景重跑一遍 GO 与 KEGG**，按条目 ID 并排输出 `p.adjust` 与 Count 的差异表（`enrichment_background_sensitivity.csv`），让背景选择带来的影响可见、可报告；
- 记录背景来源与 **MD5 指纹**、注释包精确版本、KEGG 实际运行模式（离线缓存 / 在线）、缓存指纹、基因集大小窗口（min/max gs size）；
- KEGG 主表按严格 `p.adjust` 阈值筛选，**被排除的条目单独留表**而非丢弃，便于复核筛选口径。

### 2. GEO 多探针折叠与方向冲突（`06_geo_validation.R`）

同一基因在芯片上常对应多个探针，直接合并会引入偏倚。此处显式声明折叠规则：**每基因保留一行，优先取输入名即官方符号的那行，其次 adj_p_value 最小，再次 |log2FC| 更大**；药理学别名映射（如 COX2 → PTGS2）**不应用于 GEO 数据**。

同时统计并输出多探针基因数与**探针间方向冲突的基因数**，使折叠带来的信息损失可量化。输入缺失时按 `require_geo` 决定报错或跳过，两种路径都留 QC 记录，不静默继续。

### 3. 统计量列名的精确匹配（`utils_gene_symbol.R`）

列名解析区分两种策略，直接关系统计结论正确性：模糊匹配（`np_find_column`）末位做子串匹配，用于容错识别基因列；但**统计量列必须精确匹配**（`np_find_column_exact`，忽略大小写与标点、不做包含匹配）。

原因是子串匹配会把 `abs_log2FC` 误认成 `log2FC`——**fold change 符号被丢掉，所有下调基因都会被当成上调**；也会把 `adj_p_value` 误认成原始 `p_value`，让显著性判断失去多重比较校正。GEO 差异表候选列名统一收敛为一份常量，供输入检查、界面校验与清洗三处共用，避免「检查通过、后续阶段才报缺列」。

### 4. 网络拓扑的蒙特卡洛零模型检验（`utils_network_diagnostics.R`）

不满足于报告 degree / centrality 的绝对值，而是把观测值放进随机化零分布做经验检验：

- 经验 p 值采用 `(1 + #{null ≥ observed}) / (n + 1)` 的加一修正，**避免报出 p = 0**；
- 同时给出零分布均值、标准差、z 分数、**蒙特卡洛标准误**与**当前抽样次数下可达的最小 p 值**；
- 零分布样本不足或存在非有限值时显式返回 `incomplete_or_nonfinite_null` 状态，而不是返回一个看起来正常的数字；
- 中心性计算前先剔除孤立点并取诱导子图，避免零度节点污染距离类指标。

### 5. 流程骨架与 QC 留痕（`04_build_ppi_network.R`）

PPI 阶段提取主连通子图，以同一份节点/边/中心性分别渲染拓扑与同心圆两种布局，并把节点数、边数、中心性计算方法、边的配色与透明度区间、标注规则一并写入 QC 表——图形参数与网络规模同源留档，便于投稿时溯源。

## 四、可运行性说明（重要）

**本仓库是方法学节选，不是完整可运行的发行版。**

脚本依赖的 IO 与配置层（`np_read_csv` / `np_paths` / `np_cfg_get` / `_stage_setup.R` 等）、富集与网络构建的具体实现函数、离线数据库、图形界面均未包含。直接 `Rscript` 运行会因缺少依赖而失败。公开目的是供**代码审阅**，不是软件分发。

## 五、版权与使用许可

**保留所有权利（All rights reserved）。**

本仓库仅供学术评审与方法学交流查看，**未授予**任何使用、复制、修改或再分发的许可。完整系统为作者独立开发的软件产品，不在本仓库公开范围内。

---

## English summary

A small methodological excerpt (R, ~756 lines) from a network-pharmacology analysis pipeline maintained by the author. Highlights: **background-set sensitivity analysis** for GO/KEGG enrichment (re-running against the default annotated background and reporting per-term differences, with background MD5 and annotation-package provenance); an explicit **multi-probe collapsing rule** for GEO data with direction-conflict accounting; **exact-match resolution of statistic columns** preventing `abs_log2FC` from being read as `log2FC` (which would flip every down-regulated gene to up) and `adj_p_value` as raw `p_value`; and **Monte Carlo null-model testing of network topology** (add-one empirical p-values, z-scores, Monte Carlo standard error, minimum attainable p).

This repository is a **read-only excerpt for code review**, not a runnable distribution: IO/configuration helpers, core implementation functions, offline databases and the GUI are intentionally excluded. All rights reserved; no license to use, copy or redistribute is granted.
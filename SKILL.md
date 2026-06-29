---
name: omics-viz
description: >-
  单细胞/泛癌组学数据的发表级可视化方法库（scRNA-seq / TCR / BCR / SCENIC / bulk-TCGA）。
  蒸馏自两篇 Pan-cancer single-cell 图谱（B 细胞 / T 细胞）的作图代码，全部用可移植的
  base ggplot2 + ComplexHeatmap 重写，不依赖 sscVis/sscClust/Startrac 等自研包。覆盖：
  UMAP/tSNE 着色散点与基因密度图、DotPlot、分组小提琴、矩阵热图（含组成/频率/相关）、
  Ro/e 组织分布富集、南丁格尔玫瑰图、STARTRAC 克隆动力学（迁移 pMigr / 转化 pTrans / 扩增）、
  组成堆叠柱、boxplot/barplot+显著性、相关散点、火山图、GSEA NES、SCENIC RSS/调控网络、
  Kaplan-Meier 生存与 HR meta 森林图、拟时序基因动态热图与单基因轨迹曲线、
  RNA velocity / diffusion map / DPT / CellRank（Python）。
  当用户需要对单细胞或组学结果作图、复现这类发表级图表、或问"这种图怎么画"时使用。
---

# omics-viz · 组学可视化方法库

蒸馏自两篇泛癌单细胞图谱论文的作图代码（见 `reference/` 中的 PDF），把其中的可视化手法
整理成**可移植、可直接套用**的模板。设计目标：拿到自己的数据就能改改列名跑出同款图，
**不需要安装** sscVis / sscClust / Startrac / scPip 等课题组自研包。

## 何时用这个 skill

- 用户在做单细胞 / 空间 / TCR-BCR / bulk 组学的**结果作图**，想要"论文同款"的图；
- 用户问某种组学图"怎么画"、"用什么包"、"配色/显著性怎么标"；
- 需要把一段依赖 `ssc.plot.*` / `plotMatrix.simple` / `do.tissueDist` 的旧代码**改成不依赖自研包**的版本；
- 需要 Ro/e 组织富集、南丁格尔玫瑰、STARTRAC 克隆指标、拟时序基因热图、RNA velocity 这类**专门手法**。

## 使用方式（重要）

1. **先看本页方法目录**，按需求定位到对应模块；
2. **再 `Read` 对应的 `references/*.R` 或 `.py`** 取出可运行模板——不要凭记忆写，模板里有踩过坑的参数细节；
3. **所有图都先读 `references/00_theme_palette.R`**：它定义了统一主题、配色、字号、栅格化、pt→mm 等全库共用约定，是其它模块的前置；
4. 把模板里的**输入数据结构注释**对到用户的数据（改列名 / assay 名），保留美学参数。

## 方法目录

> "原 sscVis 对应"列标注了该模板替代的自研函数，便于迁移旧代码。★ = 该论文体系的招牌手法。

| # | 方法 | 模块文件 | 可移植核心函数 | 原 sscVis/自研对应 |
|---|------|----------|----------------|--------------------|
| 00 | **主题 / 配色 / 美学基准**（前置） | `references/00_theme_palette.R` | `theme_pub()`, `pal_*`, `clamp_z()`, `roe_palette()` | 全库共用约定 |
| 01 | 降维着色散点（离散聚类 + 基因表达 + 基因密度） | `references/01_dimplot.R` | `dim_plot()`, `feature_plot()`, `gene_density()` | `ssc.plot.tsne`, `ssc.plot.GeneDensity` |
| 02 | DotPlot 点图 + 分组小提琴 | `references/02_dotplot_violin.R` | `dot_plot()`, `group_violin()` | `ssc.plot.violin`, Seurat `DotPlot` |
| 03 | **矩阵热图底座**（z-score / 相关 / 数值标注 / 行列聚类 / 注释条） | `references/03_heatmap.R` | `plot_matrix()`, `cutree_branch()` | ★`plotMatrix.simple` |
| 04 | **Ro/e 组织分布富集 + Fisher OR** | `references/04_tissue_roe.R` | `calc_roe()`, `tissue_or_test()`, `plot_roe()` | ★`do.tissueDist`, `calTissueDist` |
| 05 | **南丁格尔玫瑰图**（环形组成柱） | `references/05_nightingale_rose.R` | `nightingale_rose()` | ★`plotNightingaleRose` |
| 06 | 组成堆叠柱 + 频率组成热图 + 克隆大小 / V-J 使用 | `references/06_composition_freq.R` | `stacked_bar()`, `freq_heatmap()` | ★`do.plot.freq.heatmap` |
| 07 | **STARTRAC 克隆动力学**（迁移 / 转化 / 扩增 + 相关散点） | `references/07_clonality_startrac.R` | `plot_pmigr()`, `plot_ptrans_heatmap()`, `expa_prol_scatter()` | ★Startrac `pIndex.*` |
| 08 | 统计比较图（box/bar+显著性、相关散点、火山、误差棒） | `references/08_stats_compare.R` | `box_compare()`, `cor_scatter()`, `volcano()` | ggpubr 封装 |
| 09 | 富集与调控（GSEA NES、SCENIC RSS、调控网络、双向 GO） | `references/09_enrichment_regulon.R` | `gsea_heatmap()`, `rss_rank()`, `regulon_network()` | `calcRSS` 绘图 |
| 10 | 生存分析（KM 曲线 + HR pointrange + meta 森林） | `references/10_survival.R` | `km_curve()`, `hr_forest()`, `meta_forest()` | survminer/meta 封装 |
| 11 | **拟时序基因动态**（平滑热图 + 单基因轨迹曲线 + 密度 + GAM） | `references/11_pseudotime.R` | `pseudotime_heatmap()`, `gene_along_pt()`, `pt_density()` | ★`heatmap_sm`, `plotONEgene` |
| 12 | RNA velocity / diffusion map / DPT / CellRank（Python） | `references/12_python_trajectory.py` | scanpy / scvelo / cellrank 模板 | — |

## 全局设计原则（贯穿所有模块）

- **可移植第一**：只用 CRAN/Bioc 通用包（ggplot2, ggpubr, ComplexHeatmap, circlize, survminer, ggrepel, ggrastr…）。
  课题组自研函数一律给出等价重写，并在注释标注原函数名。
- **数据契约清晰**：每个函数顶部用注释写明期望的 data.frame 列名 / 矩阵行列含义 / SCE-Seurat 字段，
  方便用户对到自己的对象。
- **美学一致**：字号 6–8pt、线宽 0.3、`shape=16, stroke=0`、`outlier.shape=NA`、海量点 `ggrastr` 栅格化、
  `pt * 0.35` 换算到 mm。统一走 `00_theme_palette.R`。
- **配色规范**：离散用具名向量 `scale_*_manual`；连续 z-score 用 `rev(RdBu)`（蓝-白-红），
  Ro/e/OR/计数用暖色 `YlOrRd` / `viridis` / `magma`，相关矩阵用 `rev(RdBu)`。
- **聚类规范**：层次聚类默认 `dist = cosine/spearman` + `hclust(method="ward.D2")`，取 dendrogram 喂热图。
- **矢量友好**：图形元素用 PDF；散点/热图等海量图元栅格化（`ggrastr::geom_point_rast` 或 `use_raster=TRUE`）
  避免 PDF 过大。

## 数据来源与可追溯

- 原始作图代码：`panB/`（B 细胞，原生 ggplot2/ComplexHeatmap）、`panT/`（T 细胞，sscVis 体系 + `func.R`）。
- 对应论文 PDF：`reference/` 目录。
- 每个模板的卡片注释里保留了 `源文件:行号`，需要核对原始实现时可回溯。

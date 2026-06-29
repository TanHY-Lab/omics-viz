## =============================================================================
## 07_clonality_startrac.R — STARTRAC 克隆动力学可视化（迁移/转化/扩增）★
## 前置： source("00_theme_palette.R"); source("03_heatmap.R")
## 依赖： ggplot2, ggpubr；可选 ggExtra(边际分布)
## -----------------------------------------------------------------------------
## 计算与绘图解耦：
##  · STARTRAC 指标(expa 扩增 / migr 迁移 / tran 转化)由 Zhang 2018 Cell 提出，基于
##    克隆型在 亚群/组织 间分布的归一化 Shannon 熵。精确值用 Startrac 包计算
##    (Startrac.run() → @cluster.sig.data / @pIndex.sig.migr / @pIndex.sig.tran)。
##  · 下面给出① 无 Startrac 包时的可移植近似计算，② 全套可移植的绘图模板
##    （绘图只吃"已算好的指标长表/矩阵"，与计算无关，完全不依赖自研包）。
## 原始参考： panT Figure1.pMigr.R:65/108, Figure2.pTrans.R:63/184/479,
##            Barplot.Boxplot.OR.Index.R:558；panB Figure3.R:404, Figure6.R:553
## =============================================================================

## ---- 数据契约：Startrac 标准 5 列 ----
## data.frame(Cell_Name, clone.id, patient, majorCluster, loc)

## 归一化 Shannon 熵（0=单一，1=均匀）；mrow.entropy 同款
norm_entropy <- function(counts) {
  p <- counts[counts > 0]; p <- p / sum(p)
  if (length(p) <= 1) return(0)
  -sum(p * log2(p)) / log2(length(p))
}

## ---- 可移植近似指标（无 Startrac 包时用；精确值请用 Startrac 包）----
## 扩增 expa：每个亚群内克隆型分布的 (1 - 归一化熵)，越高=越寡克隆扩增
startrac_expa <- function(dat, cluster_col = "majorCluster", clone_col = "clone.id") {
  sapply(split(dat[[clone_col]], dat[[cluster_col]]),
         function(cl) 1 - norm_entropy(table(cl)))
}
## 转化 tran：每个克隆型跨亚群分布的熵，再按亚群汇总（克隆在多亚群间"流动"程度）
startrac_tran <- function(dat, cluster_col = "majorCluster", clone_col = "clone.id") {
  per_clone <- sapply(split(dat[[cluster_col]], dat[[clone_col]]),
                      function(cs) norm_entropy(table(cs)))
  per_clone
}

## -----------------------------------------------------------------------------
## plot_pmigr(): 迁移指数箱线图（按 N-P / P-T 等配对分面）
##   df  long: cluster, value, index(配对类型)
## 原始参考： Figure1.pMigr.R:65
## -----------------------------------------------------------------------------
plot_pmigr <- function(df, cluster = "cluster", value = "value", index = "index",
                       hline = 0.1, palette = pal_migr) {
  ggpubr::ggboxplot(df, x = cluster, y = value, color = index, fill = index,
                    add = "jitter", outlier.shape = NA, alpha = 0.5) +
    facet_wrap(stats::reformulate(index), ncol = 1) +
    scale_color_manual(values = palette) + scale_fill_manual(values = palette) +
    geom_hline(yintercept = hline, linetype = "dashed", color = "grey") +
    theme_pub(rotate_x = 90) + labs(x = NULL)
}

## -----------------------------------------------------------------------------
## plot_ptrans_heatmap(): 跨癌种 指标 z-score 热图（行=癌种, 列=亚群）
##   mat  癌种 × 亚群 的 pMigr/pTrans 矩阵
##   低于 th 的值置零去噪，行 z-score 后截断
## 原始参考： Figure2.pTrans.R:63-107
## -----------------------------------------------------------------------------
plot_ptrans_heatmap <- function(mat, th = 0.1, z = 3, column_split = NULL,
                                name = "row Z(pTrans)") {
  mat <- as.matrix(mat); mat[abs(mat) < th] <- 0
  matz <- row_zscore(mat, z)                      # safe 行 z-score（置零后常数行→0）
  plot_matrix(matz, col = col_zscore(-z, 0, z), name = name,
              cluster_rows = TRUE, cluster_columns = FALSE,
              dist_method = "cosine", column_split = column_split,
              row_names_size = 8, column_names_size = 8)
}

## -----------------------------------------------------------------------------
## plot_ptrans_bar(): 单亚群转化去向柱图（如 terminal Tex → 各状态）
##   df  long: index(去向状态), value
## 原始参考： Figure2.pTrans.R:184
## -----------------------------------------------------------------------------
plot_ptrans_bar <- function(df, index = "index", value = "value", hline = 0.1) {
  df[[index]] <- factor(df[[index]], levels = df[[index]][order(df[[value]])])
  ggplot(df, aes(.data[[index]], .data[[value]])) +
    geom_col(fill = "steelblue", color = NA, width = 0.8) +
    geom_hline(yintercept = hline, linetype = "dashed", alpha = 0.8) +
    theme_pub(rotate_x = 60) + labs(x = NULL, y = "pTrans")
}

## -----------------------------------------------------------------------------
## expa_prol_scatter(): 扩增指数 × 增殖频率 双维散点（功能分层）
##   df  cluster, expa, prol_freq, lineage(CD4/CD8), size
## 原始参考： Barplot.Boxplot.OR.Index.R:558
## -----------------------------------------------------------------------------
expa_prol_scatter <- function(df, x = "prol_freq", y = "expa", label = "cluster",
                              lineage = "lineage", size = "size", palette = NULL) {
  if (is.null(palette)) palette <- named_palette(unique(df[[label]]))
  ggplot(df, aes(.data[[x]], .data[[y]])) +
    geom_point(aes(fill = .data[[label]], shape = .data[[lineage]], size = .data[[size]]),
               color = "black", stroke = 0.2) +
    scale_shape_manual(values = c(CD4 = 22, CD8 = 21)) +     # 方/圆区分谱系
    scale_fill_manual(values = palette, guide = "none") +
    scale_size(range = c(1, 6)) +
    geom_hline(yintercept = 0.02, linetype = "dashed") +
    geom_vline(xintercept = 0.05, linetype = "dashed") +
    ggrepel::geom_text_repel(aes(label = .data[[label]]), size = pt2mm(BASE_PT),
                             max.overlaps = Inf) +
    theme_pub() + labs(x = "Proliferating fraction", y = "Expansion index")
}

## -----------------------------------------------------------------------------
## ptrans_cor_scatter(): 两条转化路径相关散点 + 边际分布（点=患者）
##   df  path1, path2, size, group
## 原始参考： Figure2.pTrans.R:479
## -----------------------------------------------------------------------------
ptrans_cor_scatter <- function(df, path1, path2, size = NULL, color = NULL,
                               marginal = TRUE) {
  pt_layer <- if (!is.null(size) && !is.null(color))
                geom_point(aes(size = .data[[size]], color = .data[[color]]), alpha = 0.75)
              else if (!is.null(color))
                geom_point(aes(color = .data[[color]]), size = 1.5, alpha = 0.75)
              else if (!is.null(size))
                geom_point(aes(size = .data[[size]]), alpha = 0.75)
              else geom_point(size = 1.5, alpha = 0.75)
  p <- ggplot(df, aes(.data[[path1]], .data[[path2]])) + pt_layer +
    geom_smooth(method = "lm", se = FALSE, color = "blue", linewidth = 0.4) +
    ggpubr::stat_cor(aes(label = paste(after_stat(r.label), after_stat(p.label),
                                       sep = "~`,`~")), size = pt2mm(BASE_PT)) +
    geom_hline(yintercept = 0.2, linetype = "dashed", color = "grey") +
    geom_vline(xintercept = 0.2, linetype = "dashed", color = "grey") +
    theme_pub(aspect = 1)
  if (marginal && requireNamespace("ggExtra", quietly = TRUE))
    p <- ggExtra::ggMarginal(p, colour = "#FF0000", fill = "#FFA500", size = 3)
  p
}

## -----------------------------------------------------------------------------
## 示例
## -----------------------------------------------------------------------------
if (FALSE) {
  save_plot(plot_pmigr(migr_long), "out/pmigr.pdf", 5, 6, raster = FALSE)
  save_pdf_ht(plot_ptrans_heatmap(ptrans_mat), "out/ptrans_heat.pdf", 8, 6)
  save_plot(plot_ptrans_bar(tran_df), "out/ptrans_bar.pdf", 4, 4, raster = FALSE)
  save_plot(expa_prol_scatter(idx_df), "out/expa_prol.pdf", 6, 5, raster = FALSE)
}

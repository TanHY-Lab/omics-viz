## =============================================================================
## 03_heatmap.R — 矩阵热图底座（plotMatrix.simple 的可移植重写）
## 前置： source("00_theme_palette.R")
## 依赖： ComplexHeatmap, circlize（均为 Bioconductor 通用包）
## -----------------------------------------------------------------------------
## 这是全库最重要的复用底座：Ro/e、OR、NES、相关矩阵、TCR-sharing、伪bulk 表达谱
## 等所有"行×列矩阵"图都走 plot_matrix()。
## 替代： sscVis::plotMatrix.simple / sscClust:::plot.matrix.simple
## 原始参考： panB Figure1.R:438/1010, Figure3.R:628, Figure4.R:582；panT func.R:335
## =============================================================================

suppressPackageStartupMessages({
  library(ComplexHeatmap); library(circlize); library(grid)
})
# source("00_theme_palette.R")  # 取 col_zscore/col_roe/cutree_branch/row_zscore 等

## -----------------------------------------------------------------------------
## plot_matrix(): 通用矩阵热图
##   mat            数值矩阵，rownames=特征(基因/亚群)，colnames=样本/亚群
##   col            连续色: colorRamp2 对象(如 col_zscore())；
##                  离散色: 具名向量 c("0"="lightgray","1"="steelblue")（按 mat 取值匹配）
##   name           图例标题，可用 expression(italic(R)[o/e]) 等
##   cluster_rows / cluster_columns
##                  TRUE=按 dist_method 聚类; FALSE=不聚类; 或直接传 dendrogram
##   dist_method    "cosine"/"spearman"/"euclidean"（cutree_branch 用，见 00_）
##   show_number    TRUE 时在每格用 number_fmt 标数值（panB 招牌 cell_fun）
##   cell_size      给定则锁定每格物理尺寸(inch)，热图大小= n*cell_size（论文常用 0.12）
##   *_annotation   ComplexHeatmap 的 HeatmapAnnotation / rowAnnotation 对象
##   row_split / column_split  整数(k 分块) 或 因子向量
## 返回 Heatmap 对象（用 draw() 或 print() 出图；存盘见 save_pdf_ht()）
## -----------------------------------------------------------------------------
plot_matrix <- function(mat, col = col_zscore(), name = "value",
                        cluster_rows = TRUE, cluster_columns = TRUE,
                        dist_method = "cosine", hclust_method = "ward.D2",
                        z_lo = NULL, z_hi = NULL,
                        show_number = FALSE, number_fmt = "%.1f",
                        number_size = 6, number_color = "black",
                        cell_size = NULL,
                        top_annotation = NULL, left_annotation = NULL,
                        right_annotation = NULL,
                        row_split = NULL, column_split = NULL,
                        row_names_size = 8, column_names_size = 8,
                        show_row_dend = TRUE, show_column_dend = TRUE,
                        raster = TRUE, ...) {
  mat <- as.matrix(mat)
  if (!is.null(z_lo) || !is.null(z_hi)) {
    mat <- clamp(mat, ifelse(is.null(z_lo), min(mat), z_lo),
                       ifelse(is.null(z_hi), max(mat), z_hi))
  }
  ## 聚类：TRUE → 算 dendrogram；dendrogram → 直接用；FALSE → 不聚类
  rc <- if (isTRUE(cluster_rows))    cutree_branch(mat,   dist_method, hclust_method)
        else cluster_rows
  cc <- if (isTRUE(cluster_columns)) cutree_branch(t(mat), dist_method, hclust_method)
        else cluster_columns

  ## 数值标注（panB 风格 cell_fun）
  cf <- NULL
  if (show_number) {
    cf <- function(j, i, x, y, w, h, fill) {
      grid.text(sprintf(number_fmt, mat[i, j]), x, y,
                gp = gpar(fontsize = number_size, col = number_color))
    }
  }
  ## 物理尺寸锁定（每格固定 inch）—— 让不同热图的格子大小一致
  wd <- if (!is.null(cell_size)) ncol(mat) * unit(cell_size, "inch") else NULL
  ht <- if (!is.null(cell_size)) nrow(mat) * unit(cell_size, "inch") else NULL

  ## ComplexHeatmap 的 @name 只接受字符串；要用 expression 当图例标题须走 legend_param
  ht_name <- if (is.character(name)) name else "value"
  legend_param <- if (is.character(name)) list() else list(title = name)

  Heatmap(mat, name = ht_name, col = col,
          heatmap_legend_param = legend_param,
          cluster_rows = rc, cluster_columns = cc,
          show_row_dend = show_row_dend, show_column_dend = show_column_dend,
          row_split = row_split, column_split = column_split,
          cell_fun = cf,
          top_annotation = top_annotation,
          left_annotation = left_annotation, right_annotation = right_annotation,
          width = wd, height = ht,
          row_names_gp = gpar(fontsize = row_names_size),
          column_names_gp = gpar(fontsize = column_names_size),
          row_dend_width = unit(1.5, "cm"), column_dend_height = unit(1.5, "cm"),
          rect_gp = if (raster) gpar(col = NA) else gpar(col = "white", lwd = 0.5),
          use_raster = raster, raster_quality = 3, ...)
}

## 存盘：ComplexHeatmap 要用 pdf()/png() 设备包住 draw()
save_pdf_ht <- function(ht, file, width = 4, height = 5) {
  dir.create(dirname(file), showWarnings = FALSE, recursive = TRUE)
  if (grepl("\\.png$", file)) png(file, width = width, height = height,
                                  units = "in", res = 300)
  else pdf(file, width = width, height = height)
  draw(ht, merge_legend = TRUE); dev.off(); invisible(file)
}

## -----------------------------------------------------------------------------
## aggregate_expr(): 单细胞 → 伪bulk 表达矩阵（ssc.average.cell 的矩阵版）
##   expr   gene × cell 表达矩阵（log-norm）
##   group  长度=ncol(expr) 的分组向量（如 meta.cluster）
##   fun    聚合函数，默认按组求均值
## 返回 gene × group 矩阵，常接 row_zscore() 再喂 plot_matrix()
## -----------------------------------------------------------------------------
aggregate_expr <- function(expr, group, fun = rowMeans) {
  group <- as.character(group)
  sapply(split(seq_along(group), group),
         function(idx) fun(expr[, idx, drop = FALSE]))
}

## -----------------------------------------------------------------------------
## 示例 1：聚类亚群的 signature 基因 z-score 热图（最常见用法）
## -----------------------------------------------------------------------------
if (FALSE) {
  ## expr: gene×cell logcounts; cl: 每个细胞的 meta.cluster
  pb   <- aggregate_expr(expr[sig_genes, ], cl)      # gene × cluster 伪bulk
  matz <- row_zscore(pb, z = 2)                      # 行 z-score 截断 ±2
  ht <- plot_matrix(matz, col = col_zscore(-2, 0, 2), name = "Z-score",
                    cluster_columns = TRUE, cluster_rows = FALSE,
                    cell_size = 0.12, column_names_size = 8, row_names_size = 7)
  save_pdf_ht(ht, "out/sig_heatmap.pdf", width = 5, height = 6)
}

## -----------------------------------------------------------------------------
## 示例 2：相关系数矩阵热图（亚群丰度共变；panT do.plot.freq.heatmap 里的 cor.flt）
## -----------------------------------------------------------------------------
if (FALSE) {
  cmat <- cor(t(freq_mat), method = "spearman")      # 亚群×亚群 spearman 相关
  dend <- cutree_branch(freq_mat, "spearman")        # 同源聚类同时排行和列
  ht <- plot_matrix(cmat, col = col_corr(0.4), name = "Corr",
                    cluster_rows = dend, cluster_columns = dend,
                    show_number = FALSE)
  save_pdf_ht(ht, "out/corr.pdf", 6, 6)
}

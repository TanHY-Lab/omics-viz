## =============================================================================
## 01_dimplot.R — 降维着色散点（UMAP/tSNE 聚类 + 基因表达 + 双基因密度）
## 前置： source("00_theme_palette.R")
## 依赖： ggplot2, ggrepel；可选 ggrastr(栅格化), ggpointdensity(密度)
## -----------------------------------------------------------------------------
## 替代： sscVis::ssc.plot.tsne（离散/基因两种模式）、ssc.plot.GeneDensity（双基因密度）
##        以及 Seurat::DimPlot / FeaturePlot。panB 已全程用原生 ggplot2 实现这些。
## 原始参考： panB Figure1.R:464-572；panT Figure1.UMAP.DotPlot.R:42/150, Figure2.OV.R:51
## =============================================================================

## 海量点：有 ggrastr 就栅格化，否则普通点（出图再导 PNG）
.geom_pts <- function(size = 0.2, raster = TRUE, ...) {
  if (raster && requireNamespace("ggrastr", quietly = TRUE))
    ggrastr::geom_point_rast(size = size, shape = 16, stroke = 0,
                             raster.dpi = 300, ...)
  else geom_point(size = size, shape = 16, stroke = 0, ...)
}

## -----------------------------------------------------------------------------
## dim_plot(): 离散聚类着色（带 repel 文字标签）
##   df       data.frame，含 x/y 降维坐标列 + 一个分类列
##   x,y      坐标列名（如 "UMAP1","UMAP2"）
##   color    分类列名（如 "meta.cluster"）
##   palette  具名配色向量；NULL 自动生成
##   label    TRUE 在每群中位坐标 repel 标注群名
## -----------------------------------------------------------------------------
dim_plot <- function(df, x = "UMAP1", y = "UMAP2", color = "meta.cluster",
                     palette = NULL, label = TRUE, size = 0.2, raster = TRUE,
                     legend = "right") {
  df <- as.data.frame(df); df[[color]] <- as.factor(df[[color]])
  if (is.null(palette)) palette <- named_palette(levels(df[[color]]))
  p <- ggplot(df, aes(.data[[x]], .data[[y]], color = .data[[color]])) +
    .geom_pts(size = size, raster = raster) +
    scale_color_manual(values = palette, name = NULL) +
    guides(color = guide_legend(override.aes = list(size = 2))) +
    theme_dimred() + theme(legend.position = legend)
  if (label) {
    cen <- aggregate(cbind(get(x), get(y)) ~ get(color), df, median)
    colnames(cen) <- c(color, x, y)
    p <- p + ggrepel::geom_text_repel(
      data = cen, aes(.data[[x]], .data[[y]], label = .data[[color]]),
      inherit.aes = FALSE, size = pt2mm(BASE_PT), color = "black",
      bg.color = "white", bg.r = 0.15, max.overlaps = Inf)
  }
  p
}

## -----------------------------------------------------------------------------
## feature_plot(): 基因表达连续着色（单个或多基因分面）
##   emb      data.frame，含 x/y 坐标
##   expr     基因表达：命名向量(单基因) 或 gene×cell 矩阵(多基因，列对齐 emb 行)
##   genes    要画的基因（多基因时）
##   clamp_hi 表达上限截断（高表达点不至于压掉梯度），oob 用 squish
##   palette  连续色，默认 Blues 子集（panB）；也可 "viridis"
## -----------------------------------------------------------------------------
feature_plot <- function(emb, expr, genes = NULL, x = "UMAP1", y = "UMAP2",
                         clamp_lo = 0, clamp_hi = NULL, ncol = NULL,
                         palette = brewer.pal(9, "Blues")[c(1,2,5,6,7,8,9)],
                         size = 0.3, raster = TRUE, order_by_value = TRUE) {
  emb <- as.data.frame(emb)
  if (is.null(dim(expr))) {                       # 单基因向量
    long <- data.frame(emb[c(x,y)], gene = "gene", value = as.numeric(expr))
  } else {
    if (is.null(genes)) genes <- rownames(expr)
    long <- do.call(rbind, lapply(genes, function(g)
      data.frame(emb[c(x,y)], gene = g, value = as.numeric(expr[g, ]))))
    long$gene <- factor(long$gene, levels = genes)
  }
  if (order_by_value) long <- long[order(long$value), ]   # 高表达点压顶
  if (is.null(clamp_hi)) clamp_hi <- quantile(long$value, 0.99)
  ggplot(long, aes(.data[[x]], .data[[y]], color = value)) +
    .geom_pts(size = size, raster = raster) +
    scale_color_gradientn(colours = palette,
                          limits = c(clamp_lo, clamp_hi),
                          oob = scales::squish, name = "Exp") +
    facet_wrap(~gene, ncol = ncol) +
    theme_dimred()
}

## -----------------------------------------------------------------------------
## gene_density2d(): 双基因表达二维密度（DP/SP/SP/DN 象限 + Fisher OR）
##   df       data.frame，含两个基因的 z-score 列
##   gx, gy   两个基因列名
##   expT     阳性阈值 c(thr_x, thr_y)，默认 z=0.3（panT 用 0.3）
##   标题自动附 共表达的 Fisher OR 与 p（gx>thr & gy>thr vs 其余）
## 替代： ssc.plot.GeneDensity
## 原始参考： panT Figure2.stemLike.R:246, Figure2.intraTex.TCRSharing.R:156
## -----------------------------------------------------------------------------
gene_density2d <- function(df, gx, gy, expT = c(0.3, 0.3), title = NULL) {
  df <- as.data.frame(df)
  posx <- df[[gx]] > expT[1]; posy <- df[[gy]] > expT[2]
  ft <- fisher.test(table(posx, posy))
  if (is.null(title))
    title <- sprintf("OR=%.2f, p=%.1e", unname(ft$estimate), ft$p.value)
  base <- ggplot(df, aes(.data[[gx]], .data[[gy]]))
  pts <- if (requireNamespace("ggpointdensity", quietly = TRUE))
           ggpointdensity::geom_pointdensity(size = 0.4)
         else geom_point(size = 0.4, shape = 16, stroke = 0, alpha = 0.3)
  base + pts +
    scale_color_viridis_c(name = "density") +
    geom_vline(xintercept = expT[1], linetype = "dashed", color = "grey40") +
    geom_hline(yintercept = expT[2], linetype = "dashed", color = "grey40") +
    labs(title = title) + theme_pub(aspect = 1)
}

## -----------------------------------------------------------------------------
## 示例
## -----------------------------------------------------------------------------
if (FALSE) {
  save_plot(dim_plot(meta, "UMAP1", "UMAP2", "meta.cluster"),
            "out/umap_cluster.png", 5, 4)                       # 离散
  save_plot(feature_plot(meta, expr, c("CD8A","CXCL13","TCF7"), ncol = 3),
            "out/umap_genes.png", 9, 3)                         # 多基因
  ## 单基因平滑密度可直接用 Nebulosa::plot_density(seurat_obj, "FCRL4")（panB Figure7.R:956）
  save_plot(gene_density2d(zdf, "CXCL13", "FOXP3"), "out/density2d.pdf", 4, 4)
}

## =============================================================================
## 11_pseudotime.R — 拟时序基因动态（平滑热图 + 单基因轨迹曲线 + 密度 + 模块评分）
## 前置： source("00_theme_palette.R"); source("03_heatmap.R")
## 依赖： ggplot2, ggpubr, ComplexHeatmap, zoo；可选 ggrastr
## -----------------------------------------------------------------------------
## 替代： panT source_dyn_func.R 的 heatmap_sm()(rollmean 平滑热图) 与 plotONEgene()
## 原始参考： panT source_dyn_func.R:11(heatmap_sm)/220(plotONEgene),
##            CD4_Tfh_Dyn.Rmd:76/98/155; panB Figure6.R:638/687(GAM)
## =============================================================================

suppressPackageStartupMessages({ library(ComplexHeatmap); library(grid); library(zoo) })

## -----------------------------------------------------------------------------
## pseudotime_heatmap(): 细胞沿 pseudotime 排序的平滑基因动态热图
##   expr        gene × cell 表达矩阵
##   pseudotime  长度 = ncol(expr) 的伪时间向量（如 dpt / monocle3 pseudotime）
##   genes       要展示的基因（常先用 GAM 选显著动态基因）
##   k           基因 k-means 分簇数；mark_genes 在右侧 anno_mark 标注
##   window      rollmean 平滑窗口（panT 用 50）
## -----------------------------------------------------------------------------
pseudotime_heatmap <- function(expr, pseudotime, genes, k = 4, window = 50,
                               mark_genes = NULL, z = 2,
                               palette = NULL, name = "Exp") {
  genes <- intersect(genes, rownames(expr))
  ord <- order(pseudotime)                       # 细胞按伪时间排序
  m   <- expr[genes, ord, drop = FALSE]
  w   <- min(window, ncol(m))
  sm  <- t(apply(m, 1, function(x) zoo::rollmean(x, w, fill = "extend")))  # 沿伪时间平滑
  z_m <- clamp_z(t(scale(t(sm))), z)
  if (is.null(palette))                           # blue2green2red（colorRamps）或 RdBu
    palette <- if (requireNamespace("colorRamps", quietly = TRUE))
                 circlize::colorRamp2(seq(-z, z, length.out = 5), colorRamps::blue2green2red(5))
               else col_zscore(-z, 0, z)
  ## 顶部 pseudotime 渐变条
  pt_sorted <- pseudotime[ord]
  top <- HeatmapAnnotation(
    pseudotime = pt_sorted,
    col = list(pseudotime = circlize::colorRamp2(range(pt_sorted), c("white", "darkblue"))),
    simple_anno_size = unit(0.3, "cm"))
  ## 右侧标注关键基因
  right <- NULL
  if (!is.null(mark_genes)) {
    idx <- which(rownames(z_m) %in% mark_genes)
    right <- rowAnnotation(mark = anno_mark(at = idx, labels = rownames(z_m)[idx],
                                            labels_gp = gpar(fontsize = 7)))
  }
  Heatmap(z_m, name = name, col = palette,
          cluster_columns = FALSE, show_column_names = FALSE,
          row_km = k, row_km_repeats = 50, show_row_names = is.null(mark_genes),
          row_names_gp = gpar(fontsize = 6),
          top_annotation = top, right_annotation = right,
          use_raster = TRUE, raster_quality = 2)
}

## -----------------------------------------------------------------------------
## gene_along_pt(): 单基因沿 pseudotime 的散点 + loess 拟合 + 导数 + 快速上调区阴影
##   expr_vec    单基因表达向量
##   pseudotime  伪时间
##   cluster     每个细胞的亚群（散点着色）
## 原始参考： source_dyn_func.R:220(plotONEgene)
## -----------------------------------------------------------------------------
gene_along_pt <- function(expr_vec, pseudotime, cluster, gene = "gene",
                          deriv_cut = 1, palette = NULL) {
  df <- data.frame(pt = pseudotime, y = expr_vec, cluster = as.factor(cluster))
  if (is.null(palette)) palette <- named_palette(levels(df$cluster))
  ## loess 拟合 + 数值导数（在均匀网格上）
  fit  <- loess(y ~ pt, data = df, span = 0.5)
  grid <- seq(min(df$pt), max(df$pt), length.out = 200)
  yhat <- predict(fit, grid)
  dY   <- c(0, diff(yhat) / diff(grid)); dY <- zoo::rollmean(dY, 5, fill = "extend")
  rise <- data.frame(grid, up = dY >= deriv_cut)
  ## 快速上调区段（导数≥cut）→ 灰底
  segs <- rise[rise$up, "grid"]
  pts <- if (requireNamespace("ggrastr", quietly = TRUE))
           ggrastr::geom_point_rast(aes(color = cluster), size = 1, shape = 16,
                                    raster.dpi = 300)
         else geom_point(aes(color = cluster), size = 1, shape = 16, stroke = 0)
  ggplot(df, aes(pt, y)) +
    { if (length(segs)) annotate("rect", xmin = min(segs), xmax = max(segs),
        ymin = -Inf, ymax = Inf, fill = "grey85", alpha = 0.5) } +
    pts +
    geom_smooth(method = "loess", se = FALSE, color = "black", linewidth = 0.8) +
    geom_line(data = data.frame(grid, dY), aes(grid, dY), linetype = 5, inherit.aes = FALSE) +
    geom_hline(yintercept = deriv_cut, color = "red", linetype = "dashed") +
    scale_color_manual(values = palette, guide = "none") +
    labs(title = gene, x = "pseudotime", y = "expression") + theme_pub()
}

## -----------------------------------------------------------------------------
## pt_density(): 亚群细胞沿 pseudotime 的密度（贴在热图上方看分化阶段顺序）
## -----------------------------------------------------------------------------
pt_density <- function(pseudotime, cluster, palette = NULL) {
  df <- data.frame(pt = pseudotime, cluster = as.factor(cluster))
  if (is.null(palette)) palette <- named_palette(levels(df$cluster))
  ggplot(df, aes(pt, fill = cluster)) +
    geom_density(linewidth = 0.2, adjust = 1.5, color = "black", alpha = 0.75) +
    scale_fill_manual(values = palette, guide = "none") +
    xlim(0, 1) + theme_void() + theme(legend.position = "none")
}

## -----------------------------------------------------------------------------
## module_score_pt(): 功能签名评分沿 pseudotime 的轨迹（loess + Pearson r/p）
##   score 由 Seurat::AddModuleScore 等预先算好
## -----------------------------------------------------------------------------
module_score_pt <- function(pseudotime, score, cluster, palette = NULL,
                            ylab = "Module score") {
  df <- data.frame(pt = pseudotime, s = score, cluster = as.factor(cluster))
  if (is.null(palette)) palette <- named_palette(levels(df$cluster))
  pts <- if (requireNamespace("ggrastr", quietly = TRUE))
           ggrastr::geom_point_rast(aes(color = cluster), size = 1, shape = 16,
                                    alpha = 0.5, raster.dpi = 300)
         else geom_point(aes(color = cluster), size = 1, shape = 16, alpha = 0.5)
  ggplot(df, aes(pt, s)) + pts +
    geom_smooth(method = "loess", se = FALSE, color = "black") +
    ggpubr::stat_cor(method = "pearson", size = pt2mm(BASE_PT)) +
    scale_color_manual(values = palette, guide = "none") +
    labs(x = "pseudotime", y = ylab) + theme_pub()
}

## -----------------------------------------------------------------------------
## 示例
## -----------------------------------------------------------------------------
if (FALSE) {
  save_pdf_ht(pseudotime_heatmap(expr, pt, dyn_genes, k = 5,
                                 mark_genes = c("TCF7","GZMB","PDCD1")),
              "out/pt_heatmap.pdf", 5, 7)
  save_plot(gene_along_pt(expr["CXCL13", ], pt, cl, gene = "CXCL13"),
            "out/CXCL13_pt.pdf", 4, 3, raster = FALSE)
  ## monocle3 轨迹图直接用 monocle3::plot_cells(cds, color_cells_by="pseudotime")
}

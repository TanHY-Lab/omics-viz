## =============================================================================
## 02_dotplot_violin.R — DotPlot 点图 + 分组小提琴
## 前置： source("00_theme_palette.R")
## -----------------------------------------------------------------------------
## 替代： Seurat::DotPlot / panB 自研 yy_Dotplot；sscVis::ssc.plot.violin
## 原始参考： panB Figure1.R:85-225(yy_Dotplot 定义), 854; panT Figure1.UMAP.DotPlot.R:339,
##            Figure1.Tc17.R:172, Figure2.OV.R:191
## =============================================================================

## -----------------------------------------------------------------------------
## dot_plot(): 分组基因点图（点大小=表达比例 pct，颜色=跨组标准化均值表达）
##   expr    gene × cell 表达矩阵（log-normalized）
##   groups  长度 = ncol(expr) 的分组向量（如 meta.cluster）
##   genes   字符向量；或命名 list（每个元素是一组基因 → 横向分块 facet）
##   clamp_scaled  标准化表达截断范围（panB 用 ±2.5）
## -----------------------------------------------------------------------------
dot_plot <- function(expr, groups, genes, clamp_scaled = 2.5, dot_max = 6,
                     palette = brewer_ramp("RdBu", 9, rev = TRUE),
                     coord_flip = FALSE) {
  groups <- as.character(groups)
  ## genes 支持命名 list → 记录分块
  if (is.list(genes)) {
    grp <- rep(names(genes), lengths(genes)); gv <- unlist(genes, use.names = FALSE)
  } else { gv <- genes; grp <- NULL }
  gv <- intersect(gv, rownames(expr))

  ## 逐 基因×组 计算 avg.exp(线性空间均值) 与 pct.exp(表达细胞比例)
  cl <- sort(unique(groups))
  res <- do.call(rbind, lapply(gv, function(g) {
    x <- expr[g, ]
    data.frame(gene = g, cluster = cl,
      avg = sapply(cl, function(k) mean(expm1(x[groups == k]))),
      pct = sapply(cl, function(k) mean(x[groups == k] > 0) * 100))
  }))
  ## 每个基因跨组 z-score 标准化颜色（Seurat DotPlot 同款）
  res$scaled <- ave(res$avg, res$gene, FUN = function(v) clamp(scale(v), -clamp_scaled, clamp_scaled))
  res$gene <- factor(res$gene, levels = gv)
  if (!is.null(grp)) res$features_group <- factor(grp[match(res$gene, gv)], levels = unique(grp))

  p <- ggplot(res, aes(gene, cluster)) +
    geom_point(aes(size = pct, color = scaled)) +
    scale_radius(range = c(0, dot_max), name = "% exp") +
    scale_color_gradientn(colors = palette, name = "scaled\nexp") +
    theme_pub(rotate_x = 90) +
    theme(panel.grid = element_line(linetype = "dashed", colour = "grey90"))
  if (!is.null(grp))
    p <- p + facet_grid(. ~ features_group, scales = "free_x", space = "free_x")
  if (coord_flip) p <- p + coord_flip()
  p
}

## -----------------------------------------------------------------------------
## group_violin(): 分组小提琴（叠箱线，z-score 表达，可加阳性阈值参考线）
##   zexpr   gene × cell 的 z-score 表达（先做行标准化）
##   groups  分组向量
##   genes   字符向量（每个基因一个分面）
##   hline   阳性阈值参考线（panT 用 z=0.3）
## -----------------------------------------------------------------------------
group_violin <- function(zexpr, groups, genes, hline = 0.3, ncol = NULL,
                         palette = NULL, ylim = c(-0.5, 2.5)) {
  genes <- intersect(genes, rownames(zexpr)); groups <- as.factor(groups)
  long <- do.call(rbind, lapply(genes, function(g)
    data.frame(group = groups, gene = g, z = as.numeric(zexpr[g, ]))))
  long$gene <- factor(long$gene, levels = genes)
  if (is.null(palette)) palette <- named_palette(levels(groups))
  ggplot(long, aes(group, z, fill = group)) +
    geom_violin(scale = "width", linewidth = 0.2, color = NA) +
    geom_boxplot(width = 0.12, outlier.shape = NA, linewidth = 0.2, fill = "white") +
    geom_hline(yintercept = hline, linetype = "dashed", color = "grey40") +
    scale_fill_manual(values = palette, guide = "none") +
    facet_wrap(~gene, ncol = ncol) +
    coord_cartesian(ylim = ylim) + labs(x = NULL, y = "z-score") +
    theme_pub(rotate_x = 90)
}

## -----------------------------------------------------------------------------
## 示例
## -----------------------------------------------------------------------------
if (FALSE) {
  ## 分块 DotPlot
  gene_blocks <- list(Naive = c("CCR7","TCF7","SELL"),
                      Cytotoxic = c("GZMB","PRF1","NKG7"),
                      Exhausted = c("PDCD1","HAVCR2","LAYN"))
  save_plot(dot_plot(expr, cl, gene_blocks), "out/dotplot.pdf", 8, 5, raster = FALSE)
  ## 小提琴（zexpr = row_zscore(expr)）
  save_plot(group_violin(row_zscore(expr), invariant, c("RORC","KLRB1","IL23R")),
            "out/violin.pdf", 6, 3, raster = FALSE)
}

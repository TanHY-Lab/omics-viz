## =============================================================================
## 08_stats_compare.R — 统计比较图（箱线/柱+显著性、相关散点、火山图、误差棒）
## 前置： source("00_theme_palette.R")
## 依赖： ggplot2, ggpubr, ggrepel；可选 ggrastr, ggforce(sina)
## -----------------------------------------------------------------------------
## 这是全库最高频的"指标 + 显著性"统计图。两条显著性路线：
##   ① ggpubr::stat_compare_means(comparisons=...) 自动标注
##   ② 预算 p 值后 geom_text/geom_signif 手动贴
## 原始参考： panB Figure2.R:140/268, Figure7.R:28; panT Barplot.Boxplot.OR.Index.R:289,
##            Figure1.pTRT.R:238, Figure4.mutation.Rmd:85
## =============================================================================

## -----------------------------------------------------------------------------
## box_compare(): 分组箱线 + 抖动点 + 组间显著性
##   df          长表
##   x,y         分组列 / 数值列
##   comparisons list(c("P","N"), c("N","T"), ...) 指定两两比较；NULL 则不标
##   method      "wilcox.test"(默认) / "t.test"；多组总检验用 method="kruskal.test"
##   sina        TRUE 用蜂群点(ggforce)替代 jitter
## -----------------------------------------------------------------------------
box_compare <- function(df, x, y, color = x, comparisons = NULL,
                        method = "wilcox.test", palette = NULL, sina = FALSE,
                        rotate_x = 0) {
  df[[x]] <- as.factor(df[[x]])
  if (is.null(palette)) palette <- named_palette(levels(df[[x]]))
  p <- ggplot(df, aes(.data[[x]], .data[[y]], color = .data[[color]])) +
    geom_boxplot(outlier.shape = NA, linewidth = LWD_THIN) +
    scale_color_manual(values = palette, guide = "none") +
    theme_pub(rotate_x = rotate_x) + labs(x = NULL)
  p <- p + (if (sina && requireNamespace("ggforce", quietly = TRUE))
              ggforce::geom_sina(size = 0.4, shape = 16)
            else geom_jitter(size = 0.4, width = 0.2, shape = 16, stroke = 0))
  if (!is.null(comparisons))
    p <- p + ggpubr::stat_compare_means(comparisons = comparisons, method = method,
                                        size = pt2mm(BASE_PT))
  p
}

## -----------------------------------------------------------------------------
## bar_mean_sd(): 均值柱 + 误差棒（SD 或 SEM）
##   df  长表; group/value; err = "sd"|"sem"
## -----------------------------------------------------------------------------
bar_mean_sd <- function(df, group, value, err = "sd", fill = NULL,
                        comparisons = NULL, palette = NULL) {
  agg <- do.call(rbind, lapply(split(df[[value]], df[[group]]), function(v)
    data.frame(m = mean(v), sd = sd(v), sem = sd(v) / sqrt(length(v)))))
  agg[[group]] <- rownames(agg); agg$e <- agg[[err]]
  if (is.null(palette)) palette <- named_palette(agg[[group]])
  ggplot(agg, aes(.data[[group]], m, fill = .data[[group]])) +
    geom_col(width = 0.7, color = NA) +
    geom_errorbar(aes(ymin = m, ymax = m + e), width = 0.2, linewidth = LWD_THIN) +
    scale_fill_manual(values = palette, guide = "none") +
    theme_pub(rotate_x = 45) + labs(x = NULL, y = value)
}

## -----------------------------------------------------------------------------
## cor_scatter(): 相关散点 + 线性拟合 + r/p 标注
##   常配 aspect=1 + coord_fixed 强调 1:1 关系
## 原始参考： panB Figure2.R:236, Figure3.R:110
## -----------------------------------------------------------------------------
cor_scatter <- function(df, x, y, color = NULL, method = "pearson",
                        fixed = FALSE, palette = NULL) {
  p <- ggplot(df, aes(.data[[x]], .data[[y]])) +
    (if (is.null(color)) geom_point(size = 0.6, shape = 16, stroke = 0)
     else geom_point(aes(color = .data[[color]]), size = 0.6, shape = 16, stroke = 0)) +
    geom_smooth(method = "lm", se = FALSE, color = "red", linewidth = 0.3) +
    ggpubr::stat_cor(method = method, size = pt2mm(BASE_PT)) +
    theme_pub(aspect = 1)
  if (!is.null(color) && !is.null(palette)) p <- p + scale_color_manual(values = palette)
  if (fixed) p <- p + coord_fixed()
  p
}

## -----------------------------------------------------------------------------
## volcano(): 差异表达火山图
##   df  含 log2FC 列、padj 列、gene 列
##   fc_cut / p_cut  阈值；超阈值的基因 repel 标名
## 原始参考： panB Figure1.R:784, Figure7.R:841
## -----------------------------------------------------------------------------
volcano <- function(df, lfc = "avg_log2FC", padj = "p_val_adj", gene = "gene",
                    fc_cut = 0.3, p_cut = 0.05, n_label = 30) {
  df <- as.data.frame(df)
  df$DE <- with(df, ifelse(get(padj) < p_cut & get(lfc) > fc_cut, "Up",
                    ifelse(get(padj) < p_cut & get(lfc) < -fc_cut, "Down", "NS")))
  ## 只给变化最大的基因贴标签
  df$lab <- NA
  ord <- order(-abs(df[[lfc]]) * (df$DE != "NS"))
  df$lab[head(ord[df$DE[ord] != "NS"], n_label)] <-
    df[[gene]][head(ord[df$DE[ord] != "NS"], n_label)]
  ggplot(df, aes(.data[[lfc]], -log10(.data[[padj]]), color = DE)) +
    geom_point(size = 0.4, shape = 16, stroke = 0) +
    scale_color_manual(values = pal_de) +
    geom_vline(xintercept = c(-fc_cut, fc_cut), linetype = "dashed", linewidth = 0.3) +
    geom_hline(yintercept = -log10(p_cut), linetype = "dashed", linewidth = 0.3) +
    ggrepel::geom_text_repel(aes(label = lab), size = pt2mm(5), max.overlaps = Inf,
                             show.legend = FALSE) +
    theme_pub() + labs(x = "log2 FC", y = "-log10 adj.P")
}

## -----------------------------------------------------------------------------
## 示例
## -----------------------------------------------------------------------------
if (FALSE) {
  save_plot(box_compare(df, "loc", "freq",
              comparisons = list(c("P","N"), c("N","T"), c("P","T"))),
            "out/box.pdf", 3, 4, raster = FALSE)
  save_plot(cor_scatter(df, "c12_freq", "c13_freq", fixed = TRUE),
            "out/cor.pdf", 4, 4, raster = FALSE)
  save_plot(volcano(deg_df), "out/volcano.png", 5, 5)
}

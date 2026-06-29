## =============================================================================
## 06_composition_freq.R — 组成堆叠柱 + 频率组成热图
## 前置： source("00_theme_palette.R"); source("03_heatmap.R")
## -----------------------------------------------------------------------------
## 替代： panT func.R 的 do.plot.freq.heatmap()（频率热图 + 顶部组成柱 + 右侧箱线）
## 原始参考： panB Figure1.R:385/604, Figure2.R:584(组成柱), Figure4.R:699(克隆大小);
##            panT func.R:1140-1366(freq.heatmap), FigureS4.tcr_clonality.R:33
## =============================================================================

## -----------------------------------------------------------------------------
## stacked_bar(): 组成堆叠百分比柱（position="fill"）
##   df      长表，一行一个观测
##   x       x 轴分组（如 Cancer / Tissue / cluster）
##   fill    堆叠填充因子（如 isotype / cloneSize / subset）；用 factor 控堆叠顺序
##   weight  计数列名；NULL 则按行计数
##   flip    TRUE 横排
## -----------------------------------------------------------------------------
stacked_bar <- function(df, x, fill, weight = NULL, palette = NULL,
                        flip = FALSE, position = "fill") {
  df <- as.data.frame(df); df[[fill]] <- as.factor(df[[fill]])
  if (is.null(palette)) palette <- named_palette(levels(df[[fill]]))
  aes_w <- if (is.null(weight)) aes(.data[[x]], fill = .data[[fill]])
           else aes(.data[[x]], y = .data[[weight]], fill = .data[[fill]])
  p <- ggplot(df, aes_w) +
    (if (is.null(weight)) geom_bar(position = position, width = 0.8)
     else geom_bar(stat = "identity", position = position, width = 0.8)) +
    scale_fill_manual(values = palette, name = fill) +
    labs(y = if (position == "fill") "Fraction" else "Count") +
    theme_pub(rotate_x = if (flip) 0 else 60)
  if (flip) p <- p + coord_flip()
  p
}

## -----------------------------------------------------------------------------
## freq_heatmap(): 频率组成热图 —— 样本×亚群频率矩阵，配顶部组成柱 + 右侧箱线
##   freq_mat     亚群(行) × 样本(列) 的频率矩阵（列和≈100 或 1）
##   sample_anno  命名向量：样本 → cancerType（顶部色条 + 列分组）
##   cluster_col  命名向量：亚群 → 颜色（组成柱/箱线着色）
##   bin          TRUE 用 magma 分箱(每 5% 一档，panT 风)；FALSE 用行 z-score
## -----------------------------------------------------------------------------
freq_heatmap <- function(freq_mat, sample_anno = NULL, cluster_col = NULL,
                         bin = TRUE, k_column = 1, name = "Freq") {
  freq_mat <- as.matrix(freq_mat)
  if (is.null(cluster_col)) cluster_col <- named_palette(rownames(freq_mat))

  ## 顶部注释：cancerType 色条 + 每列样本的亚群组成柱（anno_barplot）
  top <- NULL
  if (!is.null(sample_anno)) {
    sa <- sample_anno[colnames(freq_mat)]
    ct_col <- named_palette(unique(sa))
    top <- HeatmapAnnotation(
      cancerType = sa,
      composition = anno_barplot(t(freq_mat),
        gp = gpar(fill = cluster_col[rownames(freq_mat)], col = NA),
        bar_width = 1, height = unit(2.5, "cm"), border = FALSE),
      col = list(cancerType = ct_col),
      simple_anno_size = unit(0.4, "cm"))
  }
  ## 右侧注释：每个亚群在所有样本的频率箱线
  right <- rowAnnotation(
    overall = anno_boxplot(freq_mat, outline = FALSE, width = unit(3, "cm"),
      gp = gpar(fill = cluster_col[rownames(freq_mat)])))

  if (bin) {
    mat <- pmin(floor(freq_mat * 100 / 5), 9)          # 每 5% 一档，封顶 9
    col <- structure(rev(viridis::magma(10)), names = 0:9)
    Heatmap(mat, name = name, col = col,
            top_annotation = top, right_annotation = right,
            column_split = if (k_column >= 2) k_column else NULL,
            cluster_rows = cutree_branch(freq_mat, "spearman"),
            cluster_columns = cutree_branch(t(freq_mat), "euclidean"),
            row_names_gp = gpar(fontsize = 8), show_column_names = FALSE,
            use_raster = TRUE, raster_quality = 3,
            heatmap_legend_param = list(at = 0:9,
              labels = sprintf("%d%%-%d%%", 5 * (0:9), c(5 * (1:9), 100))))
  } else {
    plot_matrix(row_zscore(freq_mat), col = col_zscore(-3, 0, 3), name = name,
                top_annotation = top, right_annotation = right,
                cluster_rows = TRUE, cluster_columns = TRUE,
                dist_method = "spearman", show_column_names = FALSE)
  }
}

## -----------------------------------------------------------------------------
## 示例
## -----------------------------------------------------------------------------
if (FALSE) {
  ## 组成堆叠柱：各癌种 IgH 同种型组成
  save_plot(stacked_bar(bcr_df, "Cancer", "c_call", flip = TRUE),
            "out/isotype_bar.pdf", 5, 4, raster = FALSE)
  ## 克隆大小堆叠（cloneSize 因子: >3 / 3 / 2 / 1）
  save_plot(stacked_bar(tcr_df, "meta.cluster", "cloneSize",
              palette = c(">=3"="#e76f51","3"="#f4a261","2"="#e9c46a","1"="#2a9d8f")),
            "out/clonesize_bar.pdf", 6, 4, raster = FALSE)
  ## 频率组成热图
  save_pdf_ht(freq_heatmap(freq_mat, sample_anno, cluster_col, bin = TRUE),
              "out/freq_heatmap.pdf", 8, 8)
}

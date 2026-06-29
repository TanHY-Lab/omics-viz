## =============================================================================
## 09_enrichment_regulon.R — 富集与调控（GSEA NES / SCENIC RSS / 调控网络 / GO）
## 前置： source("00_theme_palette.R"); source("03_heatmap.R")
## 依赖： ggplot2, ggpubr, ggrepel；可选 ggrastr, igraph, ggraph
## -----------------------------------------------------------------------------
## 替代： SCENIC::calcRSS 的绘图部分（计算保留），GSEA 结果的统一呈现
## 原始参考： panT Figure1.gsea.R:125/276, Figure2.TF.R:45,
##            scenic/run.scenic.step6.comb.R:30(RSS)/82(网络)；panB Figure6.R:431/509
## =============================================================================

## -----------------------------------------------------------------------------
## gsea_heatmap(): 通路 NES 跨亚群热图（不显著的置零）
##   nes  pathway × cluster 的 NES 矩阵
##   fdr  同形状 FDR 矩阵（>fdr_cut 的格子 NES 置 0）
## -----------------------------------------------------------------------------
gsea_heatmap <- function(nes, fdr = NULL, fdr_cut = 0.05, z = 3, name = "NES") {
  nes <- as.matrix(nes)
  if (!is.null(fdr)) nes[as.matrix(fdr) > fdr_cut] <- 0
  plot_matrix(clamp(nes, -z, z), col = col_zscore(-z, 0, z), name = name,
              cluster_rows = TRUE, cluster_columns = TRUE, dist_method = "cosine",
              row_names_size = 0, column_names_size = 8)   # 通路太多则隐藏行名
}

## -----------------------------------------------------------------------------
## gsea_bar(): 单组通路 NES 条图（显著者标星）
##   df  Description, NES, fdr[, cluster]
## -----------------------------------------------------------------------------
gsea_bar <- function(df, desc = "Description", nes = "NES", fdr = "fdr",
                     cluster = NULL, palette = NULL) {
  df <- as.data.frame(df)
  df[[desc]] <- factor(df[[desc]], levels = df[[desc]][order(df[[nes]])])
  df$star <- ifelse(df[[fdr]] < 0.05, "*", "")
  fillv <- if (is.null(cluster)) NULL else df[[cluster]]
  p <- ggplot(df, aes(.data[[desc]], .data[[nes]])) +
    geom_col(aes(fill = if (is.null(cluster)) NULL else .data[[cluster]]),
             color = NA, width = 0.8) +
    geom_text(aes(label = star), hjust = -0.2, size = pt2mm(BASE_PT + 2)) +
    coord_flip() + theme_pub() + labs(x = NULL)
  if (!is.null(cluster)) {
    if (is.null(palette)) palette <- named_palette(unique(df[[cluster]]))
    p <- p + scale_fill_manual(values = palette, name = cluster)
  } else p <- p + aes(fill = NULL) + geom_col(fill = "steelblue", width = 0.8)
  p
}

## -----------------------------------------------------------------------------
## rss_rank(): SCENIC Regulon Specificity Score 排序散点
##   df  geneID(regulon), rss；按 rss 降序排 rank，top_n 红色高亮 + repel 标名
## 原始参考： scenic/run.scenic.step6.comb.R:30
## -----------------------------------------------------------------------------
rss_rank <- function(df, regulon = "geneID", rss = "rss", top_n = 5) {
  df <- as.data.frame(df); df <- df[order(-df[[rss]]), ]
  df$rank <- seq_len(nrow(df)); df$top <- df$rank <= top_n
  pts <- if (requireNamespace("ggrastr", quietly = TRUE))
           ggrastr::geom_point_rast(aes(color = top), shape = 16, show.legend = FALSE)
         else geom_point(aes(color = top), shape = 16, show.legend = FALSE)
  ggplot(df, aes(rank, .data[[rss]])) + pts +
    scale_color_manual(values = pal_highlight) +
    ggrepel::geom_text_repel(data = df[df$top, ], aes(label = .data[[regulon]]),
      color = "#F8766D", size = pt2mm(BASE_PT), nudge_x = nrow(df) * 0.1,
      direction = "y", hjust = 0) +
    theme_pub() + labs(x = "Rank", y = "Regulon Specificity Score")
}

## -----------------------------------------------------------------------------
## regulon_network(): TF-target 调控网络（ggraph）
##   edges  data.frame(from=TF, to=target[, weight])
##   tf     TF 名向量（节点区分 regulator vs target）
## 原始参考： scenic/run.scenic.step6.comb.R:82
## -----------------------------------------------------------------------------
regulon_network <- function(edges, tf, layout = "fr") {
  stopifnot(requireNamespace("igraph", quietly = TRUE),
            requireNamespace("ggraph", quietly = TRUE))
  g <- igraph::graph_from_data_frame(edges, directed = TRUE)
  igraph::V(g)$isTF <- igraph::V(g)$name %in% tf
  ggraph::ggraph(g, layout = layout) +
    ggraph::geom_edge_link(alpha = 0.8, colour = "lightgray", edge_width = 0.1,
      arrow = grid::arrow(length = unit(1, "mm"))) +
    ggraph::geom_node_point(aes(shape = isTF, fill = isTF), size = 2, color = "black") +
    ggraph::geom_node_text(aes(label = name), size = pt2mm(BASE_PT), repel = TRUE) +
    scale_shape_manual(values = c("TRUE" = 21, "FALSE" = 22)) +
    scale_fill_manual(values = pal_highlight) +
    theme_void()
}

## -----------------------------------------------------------------------------
## go_diverging_bar(): 双向 GO 条形图（两组镜像，条内写通路名）
##   df  Description, log10q(=-log10 qvalue), group(两组)
## 原始参考： panB Figure3.R:728
## -----------------------------------------------------------------------------
go_diverging_bar <- function(df, desc = "Description", val = "log10q",
                             group = "group", palette = NULL) {
  grps <- unique(df[[group]]); stopifnot(length(grps) == 2)
  df$signed <- ifelse(df[[group]] == grps[1], -df[[val]], df[[val]])
  if (is.null(palette)) palette <- setNames(c("#0f7b9f", "#d83215"), grps)
  ggplot(df, aes(stats::reorder(.data[[desc]], signed), signed, fill = .data[[group]])) +
    geom_col(width = 0.8) +
    geom_text(aes(y = 0, label = .data[[desc]]), size = pt2mm(BASE_PT)) +
    scale_fill_manual(values = palette) + coord_flip() +
    theme_pub() + theme(axis.text.y = element_blank()) +
    labs(x = NULL, y = "-log10(q)  (left | right)")
}

if (FALSE) {
  save_pdf_ht(gsea_heatmap(nes_mat, fdr_mat), "out/gsea_heat.pdf", 6, 8)
  save_plot(rss_rank(rss_df), "out/rss.pdf", 2.5, 4, raster = FALSE)
  save_plot(regulon_network(edges, tf_vec), "out/network.pdf", 5, 4, raster = FALSE)
}

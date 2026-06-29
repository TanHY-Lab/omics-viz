## =============================================================================
## 04_tissue_roe.R — Ro/e 组织分布富集 + Fisher OR（招牌手法 ★）
## 前置： source("00_theme_palette.R"); source("03_heatmap.R")
## -----------------------------------------------------------------------------
## Ro/e (Ratio of observed to expected) 由 Guo et al. 2018 Nat Med 提出，量化每个细胞
## 亚群对各组织/位置(P 外周血 / N 邻近正常 / T 肿瘤)的偏好性：
##   Ro/e > 1 富集(+)， ≈1 随机(+/-)， <1 缺乏(-)。期望值取自卡方检验。
## 替代： panT func.R 的 do.tissueDist() + Startrac::calTissueDist() + test.dist.table()
## 原始参考： panT/func.R:286-401；panB Figure4.R:516-563（就地 ROIE）
## =============================================================================

## -----------------------------------------------------------------------------
## calc_roe(): 计算 Ro/e 矩阵
##   meta         cell metadata（data.frame），一行一个细胞
##   cluster_col  亚群列名（如 "meta.cluster"）
##   tissue_col   组织/位置列名（如 "loc"，取值 P/N/T）
##   tissue_order 限定并排序列（默认 c("P","N","T")，缺的自动剔除）
## 返回 cluster × tissue 的 Ro/e 矩阵
## 原理： Ro/e = observed / expected，expected = chisq.test(列联表)$expected
## -----------------------------------------------------------------------------
calc_roe <- function(meta, cluster_col = "meta.cluster", tissue_col = "loc",
                     tissue_order = c("P", "N", "T")) {
  tab <- table(meta[[cluster_col]], meta[[tissue_col]])
  keep <- intersect(tissue_order, colnames(tab))
  tab  <- tab[, keep, drop = FALSE]
  expected <- suppressWarnings(chisq.test(tab)$expected)
  roe <- as.matrix(tab) / expected
  roe
}

## 把 Ro/e 连续值离散成 -/+-/+（panT 的 cuts = c(0,0.8,1.2,Inf)）
roe_to_level <- function(roe, cuts = c(0, 0.8, 1.2, Inf)) {
  lv <- c("-", "+/-", "+")
  out <- matrix(lv[findInterval(roe, cuts)], nrow = nrow(roe),
                dimnames = dimnames(roe))
  out
}

## -----------------------------------------------------------------------------
## tissue_or_test(): 每个 亚群×组织 的 Fisher 精确检验 OR + p（test.dist.table 重写）
##   2×2 表 = [本格计数, 本亚群其它组织; 本组织其它亚群, 其余全部]
## 返回 long data.frame: cluster, tissue, count, OR, p.value, adj.p.value
##       以及 attr(.,"OR_matrix") 便于直接喂 plot_matrix()
## -----------------------------------------------------------------------------
tissue_or_test <- function(meta, cluster_col = "meta.cluster", tissue_col = "loc",
                           tissue_order = c("P", "N", "T")) {
  tab <- table(meta[[cluster_col]], meta[[tissue_col]])
  keep <- intersect(tissue_order, colnames(tab)); tab <- tab[, keep, drop = FALSE]
  tab <- as.matrix(tab)
  total <- sum(tab); rs <- rowSums(tab); cs <- colSums(tab)
  res <- do.call(rbind, lapply(rownames(tab), function(ri) {
    do.call(rbind, lapply(colnames(tab), function(cj) {
      a <- tab[ri, cj]                       # 本格
      m <- matrix(c(a, rs[ri] - a, cs[cj] - a, total - rs[ri] - cs[cj] + a), nrow = 2)
      ft <- fisher.test(m)
      data.frame(cluster = ri, tissue = cj, count = a,
                 OR = unname(ft$estimate), p.value = ft$p.value,
                 stringsAsFactors = FALSE)
    }))
  }))
  res$adj.p.value <- p.adjust(res$p.value, "BH")
  ## 顺便摊成 OR 矩阵
  or_mat <- reshape2::acast(res, cluster ~ tissue, value.var = "OR")
  attr(res, "OR_matrix") <- or_mat
  res
}

## -----------------------------------------------------------------------------
## plot_roe(): Ro/e 热图（连续暖色版 或 -/+-/+ 离散版）
##   roe      calc_roe() 的矩阵
##   discrete TRUE → 三档离散色；FALSE → 连续暖色 + 数值标注
## -----------------------------------------------------------------------------
plot_roe <- function(roe, discrete = FALSE, z_hi = 2, cluster_rows = TRUE,
                     name = expression(italic(R)[o/e])) {
  ## 聚类一律基于数值 roe（离散版的字符矩阵无法算距离）
  rc <- if (isTRUE(cluster_rows)) cutree_branch(roe, "euclidean") else cluster_rows
  if (discrete) {
    lv  <- roe_to_level(roe)
    col <- structure(rev(viridis::viridis(3)), names = c("-", "+/-", "+"))
    plot_matrix(lv, col = col, name = name, cluster_rows = rc,
                cluster_columns = FALSE)
  } else {
    plot_matrix(clamp(roe, 0, z_hi), col = col_roe(), name = name,
                cluster_rows = rc, cluster_columns = FALSE,
                show_number = TRUE, number_fmt = "%.1f", cell_size = 0.14)
  }
}

## plot_or(): OR 热图（waterfall 排序后更易读）
plot_or <- function(or_mat, z_hi = 3, cluster_rows = TRUE) {
  plot_matrix(clamp(or_mat, 0, z_hi), col = col_or(z_hi), name = expression(italic(OR)),
              cluster_rows = cluster_rows, cluster_columns = FALSE,
              show_number = TRUE, number_fmt = "%.1f", cell_size = 0.14)
}

## -----------------------------------------------------------------------------
## 完整示例
## -----------------------------------------------------------------------------
if (FALSE) {
  ## meta 需含 meta.cluster 与 loc(P/N/T) 两列
  roe <- calc_roe(meta, "meta.cluster", "loc")          # 亚群 × 组织 Ro/e
  save_pdf_ht(plot_roe(roe, discrete = FALSE),  "out/roe.pdf",      4, 6)
  save_pdf_ht(plot_roe(roe, discrete = TRUE),   "out/roe_disc.pdf", 3, 6)

  or  <- tissue_or_test(meta, "meta.cluster", "loc")    # Fisher OR long 表
  save_pdf_ht(plot_or(attr(or, "OR_matrix")),   "out/or.pdf",       4, 6)
}

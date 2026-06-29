## =============================================================================
## 00_theme_palette.R — 全库美学基准（所有模块的前置，先 source 它）
## -----------------------------------------------------------------------------
## 蒸馏自 panB（原生 ggplot2/ComplexHeatmap）与 panT（sscVis 体系）的统一作图约定。
## 只依赖通用包：ggplot2, ggpubr, RColorBrewer, circlize, ComplexHeatmap, scales。
## 用法： source("00_theme_palette.R")  然后在各模块复用下面的 theme_pub() / 配色 / helper。
## =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(scales)
  library(RColorBrewer)
  # 下面两个仅热图模块需要，按需 library：
  # library(circlize); library(ComplexHeatmap)
})

## ---- 1. 字号与单位：论文统一 6–8pt，pt→mm 用 *0.35（ggplot geom_text 的 size 单位是 mm） ----
BASE_PT   <- 7                       # 全局基准字号(pt)
pt2mm     <- function(pt) pt * 0.35  # geom_text/geom_label 的 size 用这个换算
LWD_THIN  <- 0.3                     # 盒须/线条统一细线宽

## ---- 2. 统一主题：去网格、黑色坐标轴、紧凑图例（cowplot/theme_pubr 风格的自包含版） ----
theme_pub <- function(base_size = BASE_PT, aspect = NULL, rotate_x = 0,
                      legend = "right", grid = FALSE) {
  th <- theme_bw(base_size = base_size) +
    theme(
      panel.border     = element_rect(colour = "black", fill = NA, linewidth = 0.4),
      panel.grid       = if (grid) element_line(linewidth = 0.2, colour = "grey92")
                         else element_blank(),
      axis.line        = element_blank(),
      axis.ticks       = element_line(colour = "black", linewidth = 0.3),
      axis.text        = element_text(colour = "black", size = base_size),
      axis.title       = element_text(colour = "black", size = base_size + 1),
      legend.key.size  = unit(0.35, "cm"),
      legend.text      = element_text(size = base_size),
      legend.title     = element_text(size = base_size),
      legend.position  = legend,
      plot.title       = element_text(size = base_size + 1, hjust = 0.5),
      strip.background = element_blank(),
      strip.text       = element_text(size = base_size, face = "bold")
    )
  if (!is.null(aspect)) th <- th + theme(aspect.ratio = aspect)
  if (rotate_x != 0)    th <- th + theme(axis.text.x =
      element_text(angle = rotate_x, hjust = 1, vjust = 1))
  th
}

## theme_void 风格：UMAP/密度图用（无坐标轴、正方形）
theme_dimred <- function() {
  theme_void() +
    theme(aspect.ratio = 1,
          plot.title  = element_text(size = BASE_PT + 1, hjust = 0.5),
          legend.text = element_text(size = BASE_PT))
}

## ---- 3. 离散配色：具名向量 → scale_*_manual。真实项目从外部色表读，这里给可用默认 ----
## panB 的组织/位置三色（Tumor/ANT/Blood、P/N/T）
pal_tissue <- c(Tumor = "#5BC0EB", ANT = "#9BC53D", Blood = "#C3423F",
                Normal = "#9BC53D")
pal_loc    <- c(P = "#4DBBD5FF", N = "#00A087FF", T = "#E64B35FF")   # NPG 蓝/绿/红
pal_migr   <- c("P-N" = "#4DBBD5FF", "N-P" = "#4DBBD5FF", "P-T" = "#E64B35FF")

## 高亮二色（top vs rest，如 RSS / 火山）
pal_highlight <- c("TRUE" = "#F8766D", "FALSE" = "#619CFF")
pal_de        <- c(Up = "#D83215", Down = "#0F7B9F", NS = "grey80")

## n 个区分度高的离散色（meta.cluster / cancerType 这类多类别用；优先 ggsci，缺失则 fallback）
discrete_palette <- function(n, set = c("d3","npg","igv","hue")) {
  set <- match.arg(set)
  if (set != "hue" && requireNamespace("ggsci", quietly = TRUE)) {
    pal_fun <- switch(set,
      d3  = ggsci::pal_d3("category20"),
      npg = ggsci::pal_npg("nrc"),
      igv = ggsci::pal_igv("default"))
    cols <- suppressWarnings(pal_fun(n))
    if (!any(is.na(cols)) && length(cols) >= n) return(cols[seq_len(n)])
  }
  if (requireNamespace("Polychrome", quietly = TRUE) && n > 20) {
    return(unname(Polychrome::createPalette(n, c("#5BC0EB", "#E64B35"))))
  }
  scales::hue_pal()(n)                       # 最后兜底
}
## 把离散色绑成具名向量（喂 scale_*_manual / ComplexHeatmap 注释 col=）
named_palette <- function(levels, set = "d3") {
  setNames(discrete_palette(length(levels), set), levels)
}

## ---- 4. 连续配色：热图三大色带（colorRamp2 需要 circlize） ----
## z-score：蓝-白-红，锚点 (-2, 0, 3)（panB 标准）
col_zscore <- function(lo = -2, mid = 0, hi = 3) {
  circlize::colorRamp2(c(lo, mid, hi), c("#0F7B9F", "white", "#D83215"))
}
## Ro/e（组织富集）：暖色四锚点
col_roe <- function() {
  circlize::colorRamp2(c(0, 1, 1.5, 2),
                       c("#fffde7", "#ffe0b2", "#ff9800", "#e65100"))
}
## OR（odds ratio）：白→暖
col_or <- function(hi = 3) {
  circlize::colorRamp2(c(0, 1, hi), viridis_pal()(3))
}
## 相关系数：蓝-白-红对称（panT 用 rev(RdBu)）
col_corr <- function(lim = 0.4) {
  circlize::colorRamp2(c(-lim, 0, lim), rev(brewer.pal(3, "RdBu")))
}
## 由 RColorBrewer 名生成连续色带（scale 后用 rev(RdBu)；计数/NES 用 YlOrRd）
brewer_ramp <- function(name = "RdBu", n = 7, rev = TRUE) {
  cols <- brewer.pal(n, name); if (rev) cols <- rev(cols); cols
}

## ---- 5. 数值处理 helper ----
clamp <- function(x, lo, hi) { x[x < lo] <- lo; x[x > hi] <- hi; x }
clamp_z <- function(x, z = 3) clamp(x, -z, z)
## 行 z-score（基因×样本矩阵，按行标准化并截断；常数行 sd=0 的 NaN 归零）
row_zscore <- function(m, z = 3) {
  zz <- t(scale(t(as.matrix(m)))); zz[!is.finite(zz)] <- 0; clamp_z(zz, z)
}

## ---- 6. 聚类：cosine / spearman 距离 + ward.D2，返回 dendrogram 喂热图 ----
## 替代 sscClust::run.cutree(method.distance=..., method.hclust="ward.D2")
cosine_dist <- function(m) {                 # m: 行=待聚类对象
  m <- as.matrix(m)
  nrm <- sqrt(rowSums(m^2)); nrm[nrm == 0] <- 1      # 防全零行除零→NaN
  sim <- (m %*% t(m)) / (nrm %o% nrm)
  sim[!is.finite(sim)] <- 0
  as.dist(1 - sim)
}
cutree_branch <- function(m, method = c("cosine","spearman","euclidean"),
                          hclust_method = "ward.D2") {
  method <- match.arg(method)
  d <- switch(method,
              cosine    = cosine_dist(m),
              spearman  = { cc <- cor(t(as.matrix(m)), method = "spearman")
                            cc[!is.finite(cc)] <- 0; as.dist(1 - cc) },  # 常数行→相关 NA
              euclidean = dist(m))
  as.dendrogram(hclust(d, method = hclust_method))
}

## ---- 7. 输出：海量点/热图导 PNG@300dpi，矢量元素导 PDF ----
save_plot <- function(p, file, width = 4, height = 4, dpi = 300, raster = TRUE) {
  dir.create(dirname(file), showWarnings = FALSE, recursive = TRUE)
  dev <- if (raster && grepl("\\.png$", file)) "png" else NULL
  ggsave(file, plot = p, width = width, height = height, dpi = dpi, device = dev)
  invisible(file)
}

## ---- 8. 显著性星号映射（与 ggpubr 一致） ----
p_to_star <- function(p) cut(p, c(-Inf, 1e-4, 1e-3, 1e-2, 5e-2, Inf),
                             c("****","***","**","*","ns"))
SIGNIF_MAP <- c("****" = 1e-4, "***" = 1e-3, "**" = 1e-2, "*" = 5e-2)

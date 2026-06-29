## =============================================================================
## 05_nightingale_rose.R — 南丁格尔玫瑰图 / 极坐标组成柱（招牌手法 ★）
## 前置： source("00_theme_palette.R")
## -----------------------------------------------------------------------------
## 把每个类别(如 cancerType)画成绕圈的一根柱，柱高=数量(如细胞数)，可按 group 堆叠/分色。
## 常用于展示"各癌种贡献的细胞数 / 样本数"，自带留空缺口 + 径向刻度 + 旋转标签。
## 替代： panT func.R 的 plotNightingaleRose()（原用 ggpubr::ggbarplot + coord_polar）
## 原始参考： panT/func.R:199-284
## =============================================================================

## -----------------------------------------------------------------------------
## nightingale_rose():
##   df       data.frame，一行一个 (x_col[, group_col]) 组合
##   x_col    绕圈的类别（如 "cancerType"），会按其因子顺序排到圆周上
##   y_col    柱高数值（如 "numOfCell"）
##   group_col 分色/堆叠分组（如 "pub"：published / thisStudy）；NULL 则单色
##   empty_bar 圆周上留空的缺口宽度（根，默认 2）
##   y_breaks  径向刻度（NULL 自动 pretty）
##   palette   group 的具名配色向量
## 返回 ggplot 对象
## -----------------------------------------------------------------------------
nightingale_rose <- function(df, x_col, y_col, group_col = NULL,
                             empty_bar = 2, y_breaks = NULL, y_min = NULL,
                             palette = NULL, title = NULL, label_size = 4.2) {
  df <- as.data.frame(df)
  x_levels <- if (is.factor(df[[x_col]])) levels(df[[x_col]]) else sort(unique(df[[x_col]]))
  df$.x <- factor(df[[x_col]], levels = x_levels)
  df$.y <- df[[y_col]]
  df$.g <- if (is.null(group_col)) "all" else as.character(df[[group_col]])

  ## 追加 empty_bar 行（NA），形成圆周缺口
  n_real <- length(x_levels)
  ids <- as.integer(df$.x)
  add <- data.frame(.x = NA, .y = NA, .g = NA,
                    .id = seq(n_real + 1, n_real + empty_bar))
  base <- data.frame(.x = df$.x, .y = df$.y, .g = df$.g, .id = ids)
  dat  <- rbind(base, add)

  ## 每个类别的标签位置与旋转角度（柱顶外侧；超过 -90° 翻转以保持可读）
  lab <- aggregate(.y ~ .x + .id, data = base, FUN = sum)
  n_bar <- nrow(lab) + empty_bar
  ang   <- 90 - 360 * (lab$.id - 0.5) / n_bar
  lab$hjust <- ifelse(ang < -90, 1, 0)
  lab$angle <- ifelse(ang < -90, ang + 180, ang)

  if (is.null(y_breaks)) y_breaks <- pretty(c(0, max(base$.y, na.rm = TRUE)))
  y_top <- max(y_breaks)
  if (is.null(y_min)) y_min <- -y_top / 2          # 中心留空形成"玫瑰"中空
  if (is.null(palette) && !is.null(group_col))
    palette <- named_palette(unique(df$.g))

  p <- ggplot(dat, aes(x = factor(.id), y = .y, fill = .g)) +
    geom_col(width = 0.85, color = NA, na.rm = TRUE) +
    ## 径向刻度文字
    annotate("text", x = n_bar + 0.5, y = y_breaks, label = y_breaks,
             color = "grey50", size = pt2mm(BASE_PT), hjust = 1.1) +
    ## 旋转的类别标签
    geom_text(data = lab, inherit.aes = FALSE,
              aes(x = .id, y = .y + y_top / 10, label = .x,
                  angle = angle, hjust = hjust),
              size = label_size * 0.6, color = "black", alpha = 0.8) +
    ylim(y_min, y_top) +
    coord_polar(start = 0) +
    labs(title = title) +
    theme_void() +
    theme(plot.title = element_text(hjust = 0.5),
          legend.position = "right",
          plot.margin = unit(rep(0, 4), "cm"))
  if (!is.null(group_col)) p <- p + scale_fill_manual(values = palette, name = group_col)
  else p <- p + scale_fill_manual(values = c(all = "#4DBBD5"), guide = "none")
  p
}

## -----------------------------------------------------------------------------
## 示例： 各癌种细胞数，按数据来源(已发表 / 本研究)分色
## -----------------------------------------------------------------------------
if (FALSE) {
  ## df: cancerType | pub | numOfCell
  p <- nightingale_rose(df, x_col = "cancerType", y_col = "numOfCell",
                        group_col = "pub", empty_bar = 2,
                        palette = c(published = "#3B528B", thisStudy = "#21908C"))
  save_plot(p, "out/nightingale.pdf", width = 6, height = 6, raster = FALSE)
}

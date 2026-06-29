## =============================================================================
## 10_survival.R — 生存分析（Kaplan-Meier 曲线 + HR pointrange + meta 森林图）
## 前置： source("00_theme_palette.R")
## 依赖： survival, survminer；meta(合并 HR)；可选 esc(突变效应量)
## -----------------------------------------------------------------------------
## 原始参考： panB Figure5_survival.R:218(KM)/384(HR pointrange)/479;
##            panT Figure5.TCGA_survival.R:45(meta)/86(KM), FigureS32.mut_valid.R:63
## =============================================================================

suppressPackageStartupMessages({ library(survival) })

## -----------------------------------------------------------------------------
## km_curve(): Kaplan-Meier 生存曲线（logrank p + risk table）
##   data   含 time / status(0/1) / group 列
##   分组着色用 jco 调色板（survminer 内置）
## -----------------------------------------------------------------------------
km_curve <- function(data, time = "OS.time", status = "OS", group = "category",
                     palette = "jco", title = NULL) {
  stopifnot(requireNamespace("survminer", quietly = TRUE))
  fit <- survfit(as.formula(sprintf("Surv(%s, %s) ~ %s", time, status, group)),
                 data = data)
  survminer::ggsurvplot(fit, data = data, pval = TRUE, conf.int = FALSE,
                        risk.table = TRUE, risk.table.y.text.col = TRUE,
                        palette = palette, size = 0.4, censor.size = 2,
                        ggtheme = theme_pub(), title = title)
}

## -----------------------------------------------------------------------------
## hr_forest(): pan-cancer HR pointrange 图（每癌种一个 HR + 95%CI）
##   df  cancer, HR, lower, upper[, sig]；y 轴 log2 标尺，HR=1 画基准线
##   按 HR 是否跨过 1 + 显著性着色为 Better/Worse/Neutral
## 原始参考： Figure5_survival.R:384
## -----------------------------------------------------------------------------
hr_forest <- function(df, cancer = "cancer", hr = "HR", lo = "lower", hi = "upper",
                      p = NULL, p_cut = 0.05) {
  df <- as.data.frame(df)
  df$dir <- "Neutral"
  sig <- if (is.null(p)) rep(TRUE, nrow(df)) else df[[p]] < p_cut
  df$dir[sig & df[[hr]] > 1] <- "Worse survival"
  df$dir[sig & df[[hr]] < 1] <- "Better survival"
  df[[cancer]] <- factor(df[[cancer]], levels = df[[cancer]][order(df[[hr]])])
  ggplot(df, aes(.data[[cancer]], .data[[hr]], ymin = .data[[lo]], ymax = .data[[hi]],
                 color = dir)) +
    geom_pointrange(size = 0.3) +
    geom_hline(yintercept = 1, linetype = "dashed") +
    scale_y_continuous(trans = "log2") +
    scale_color_manual(values = c(Neutral = "grey60",
      "Worse survival" = "#D83215", "Better survival" = "#0F7B9F"), name = NULL) +
    coord_flip() + theme_pub() + labs(x = NULL, y = "Hazard ratio (log2)")
}

## -----------------------------------------------------------------------------
## meta_forest(): 跨癌种随机效应 meta 合并 + 森林图
##   df  cancer, coef, coef.se（Cox 的 log-HR 与标准误；突变用 SMD 同理）
##   sm  "HR"(对 log-HR 取指数) 或 "SMD"
## 返回 metagen 对象；直接 plot 出森林图
## 原始参考： Figure5.TCGA_survival.R:45
## -----------------------------------------------------------------------------
meta_forest <- function(df, te = "coef", se = "coef.se", studlab = "cancer",
                        sm = "HR", file = NULL) {
  stopifnot(requireNamespace("meta", quietly = TRUE))
  m <- meta::metagen(TE = df[[te]], seTE = df[[se]], studlab = df[[studlab]],
                     sm = sm, common = FALSE, random = TRUE)
  if (!is.null(file)) {
    pdf(file, width = 8, height = 1 + 0.3 * nrow(df))
    meta::forest(m, test.overall.random = TRUE, digits.pval = 4, zero.pval = TRUE)
    dev.off()
  }
  m
}

## -----------------------------------------------------------------------------
## 示例
## -----------------------------------------------------------------------------
if (FALSE) {
  p <- km_curve(tcga, "OS.time", "OS", "immuneType"); print(p)
  save_plot(hr_forest(hr_df, p = "p.value"), "out/hr_forest.pdf", 4, 6, raster = FALSE)
  meta_forest(coef_df, sm = "HR", file = "out/meta.pdf")
}

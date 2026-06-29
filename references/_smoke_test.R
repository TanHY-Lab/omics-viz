## =============================================================================
## _smoke_test.R — 回归自测：合成数据 → 真渲染每个函数出图
## 用法： cd 到本目录后  Rscript _smoke_test.R
##        修改任何模块后跑一次，确认 38 项全 OK、无 FAIL。
## 需要： ggplot2 ggpubr ComplexHeatmap circlize RColorBrewer ggrepel zoo scales
##        viridis(色板) ggrastr/ggforce/igraph/ggraph/colorRamps(可选,有 fallback)
## 不测 km_curve/meta_forest（需 survminer/meta；逻辑同 ggpubr 封装）。
## =============================================================================
options(warn = -1)
args <- commandArgs(FALSE)
self <- sub("^--file=", "", args[grep("^--file=", args)])
R <- if (length(self)) dirname(normalizePath(self)) else "."
suppressMessages({
  for (f in c("00_theme_palette","03_heatmap","01_dimplot","02_dotplot_violin",
              "04_tissue_roe","05_nightingale_rose","06_composition_freq",
              "07_clonality_startrac","08_stats_compare","09_enrichment_regulon",
              "10_survival","11_pseudotime"))
    source(file.path(R, paste0(f, ".R")))
})
gg <- function(p) { ff <- tempfile(fileext=".pdf"); ggsave(ff, p, width=4, height=4); unlink(ff) }
ht <- function(h) { ff <- tempfile(fileext=".pdf"); pdf(ff); ComplexHeatmap::draw(h); dev.off(); unlink(ff) }
nfail <- 0
T <- function(nm, code) { r <- tryCatch({ force(code); "OK" },
       error=function(e){ nfail <<- nfail + 1; paste("FAIL:", conditionMessage(e)) })
       cat(sprintf("%-26s %s\n", nm, r)) }

set.seed(1)
ncell <- 300; clusters <- sprintf("CD8.c%02d", 1:6)
meta <- data.frame(cell=paste0("C",1:ncell), meta.cluster=sample(clusters,ncell,TRUE),
  loc=sample(c("P","N","T"),ncell,TRUE,c(.2,.3,.5)), UMAP1=rnorm(ncell), UMAP2=rnorm(ncell))
genes <- c(paste0("G",1:30),"CXCL13","FOXP3","TCF7","GZMB","PDCD1","CCR7","NKG7","SELL","PRF1","LAYN")
expr <- matrix(log1p(rpois(length(genes)*ncell,2)), nrow=length(genes), dimnames=list(genes,meta$cell))
zexpr <- row_zscore(expr); pt <- rank(meta$UMAP1)/ncell
samples <- paste0("S",1:10)
freq_mat <- matrix(runif(length(clusters)*10), length(clusters), dimnames=list(clusters,samples))
freq_mat <- sweep(freq_mat,2,colSums(freq_mat),"/")*100
sample_anno <- setNames(sample(c("LC","CRC"),10,TRUE), samples)

cat("== 算法正确性 ==\n")
T("clamp",        stopifnot(clamp(c(-5,0,5),-1,1)==c(-1,0,1)))
T("norm_entropy", stopifnot(abs(norm_entropy(c(1,1))-1)<1e-9, norm_entropy(c(10,0))==0))
T("cosine_dist",  { d <- as.matrix(cosine_dist(rbind(a=c(1,0),b=c(1,0),c=c(0,1))));
                    stopifnot(abs(d["a","b"])<1e-9, abs(d["a","c"]-1)<1e-9) })
T("calc_roe",     { roe <- calc_roe(meta,"meta.cluster","loc")
                    tab <- table(meta$meta.cluster,meta$loc)[,c("P","N","T")]
                    stopifnot(max(abs(roe - as.matrix(tab)/chisq.test(tab)$expected))<1e-9) })
T("tissue_or_test",{ or <- tissue_or_test(meta,"meta.cluster","loc")
                    stopifnot(!is.null(attr(or,"OR_matrix"))) })
T("startrac_expa",{ d <- data.frame(clone.id=sample(1:20,ncell,TRUE), majorCluster=meta$meta.cluster)
                    stopifnot(all(startrac_expa(d)>=0 & startrac_expa(d)<=1)) })

cat("== 绘图渲染 ==\n")
T("dim_plot",        gg(dim_plot(meta,"UMAP1","UMAP2","meta.cluster")))
T("feature_plot",    gg(feature_plot(meta,expr,c("CXCL13","TCF7","GZMB"),ncol=3)))
T("gene_density2d",  gg(gene_density2d(as.data.frame(t(zexpr)),"CXCL13","FOXP3")))
T("dot_plot",        gg(dot_plot(expr,meta$meta.cluster,list(A=c("CCR7","SELL"),B=c("GZMB","PRF1","NKG7")))))
T("group_violin",    gg(group_violin(zexpr,meta$meta.cluster,c("CXCL13","TCF7","GZMB"))))
T("plot_matrix",     ht(plot_matrix(row_zscore(aggregate_expr(expr[1:12,],meta$meta.cluster)),cell_size=0.12)))
T("plot_roe.cont",   ht(plot_roe(calc_roe(meta,"meta.cluster","loc"),discrete=FALSE)))
T("plot_roe.disc",   ht(plot_roe(calc_roe(meta,"meta.cluster","loc"),discrete=TRUE)))
T("plot_or",         ht(plot_or(attr(tissue_or_test(meta,"meta.cluster","loc"),"OR_matrix"))))
T("nightingale_rose",{ df <- data.frame(cancerType=rep(LETTERS[1:8],2),
                       pub=rep(c("published","thisStudy"),each=8), numOfCell=sample(100:9000,16))
                       gg(nightingale_rose(df,"cancerType","numOfCell","pub")) })
T("stacked_bar",     gg(stacked_bar(meta,"meta.cluster","loc")))
T("freq_heatmap.bin",ht(freq_heatmap(freq_mat,sample_anno,bin=TRUE)))
T("freq_heatmap.z",  ht(freq_heatmap(freq_mat,sample_anno,bin=FALSE)))
T("box_compare",     { df <- data.frame(loc=meta$loc, freq=runif(ncell))
                       gg(box_compare(df,"loc","freq",comparisons=list(c("P","N"),c("N","T")))) })
T("bar_mean_sd",     { df <- data.frame(loc=meta$loc, v=runif(ncell)); gg(bar_mean_sd(df,"loc","v")) })
T("cor_scatter",     { df <- data.frame(x=runif(50), y=runif(50)); gg(cor_scatter(df,"x","y",fixed=TRUE)) })
T("volcano",         { df <- data.frame(gene=genes, avg_log2FC=rnorm(length(genes)),
                       p_val_adj=runif(length(genes))^3); gg(volcano(df)) })
T("plot_pmigr",      { df <- data.frame(cluster=rep(clusters,4), value=runif(24),
                       index=rep(c("N-P","P-T"),each=12)); gg(plot_pmigr(df)) })
T("plot_ptrans_heatmap",{ m <- matrix(runif(6*length(clusters),0,0.4), nrow=6,
                       dimnames=list(paste0("ca",1:6),clusters)); ht(plot_ptrans_heatmap(m)) })
T("plot_ptrans_bar", { df <- data.frame(index=clusters, value=runif(6,0,0.3)); gg(plot_ptrans_bar(df)) })
T("expa_prol_scatter",{ df <- data.frame(cluster=clusters, prol_freq=runif(6), expa=runif(6),
                       lineage=sample(c("CD4","CD8"),6,TRUE), size=runif(6,1,5)); gg(expa_prol_scatter(df)) })
T("ptrans_cor_scatter",{ df <- data.frame(p1=runif(40), p2=runif(40)); gg(ptrans_cor_scatter(df,"p1","p2")) })
T("gsea_heatmap",    { nes <- matrix(rnorm(15*6),15,dimnames=list(paste0("path",1:15),clusters))
                       ht(gsea_heatmap(nes, matrix(runif(15*6),15))) })
T("gsea_bar",        { df <- data.frame(Description=paste0("p",1:8), NES=rnorm(8),
                       fdr=runif(8), cluster=sample(clusters,8,TRUE)); gg(gsea_bar(df,cluster="cluster")) })
T("rss_rank",        { df <- data.frame(geneID=paste0("TF",1:40), rss=sort(runif(40),decreasing=TRUE))
                       gg(rss_rank(df)) })
T("regulon_network", { e <- data.frame(from=sample(paste0("TF",1:3),20,TRUE),
                       to=paste0("g",sample(1:15,20,TRUE))); gg(regulon_network(e,paste0("TF",1:3))) })
T("go_diverging_bar",{ df <- data.frame(Description=paste0("GO",1:10), log10q=runif(10,1,10),
                       group=rep(c("c12","c13"),each=5)); gg(go_diverging_bar(df)) })
T("hr_forest",       { df <- data.frame(cancer=LETTERS[1:8], HR=exp(rnorm(8)), lower=exp(rnorm(8)-1),
                       upper=exp(rnorm(8)+1), p.value=runif(8)); gg(hr_forest(df,p="p.value")) })
T("pseudotime_heatmap",ht(pseudotime_heatmap(expr,pt,genes[1:20],k=3,mark_genes=c("CXCL13","GZMB","TCF7"))))
T("gene_along_pt",   gg(gene_along_pt(expr["CXCL13",],pt,meta$meta.cluster,gene="CXCL13")))
T("pt_density",      gg(pt_density(pt,meta$meta.cluster)))
T("module_score_pt", gg(module_score_pt(pt,runif(ncell),meta$meta.cluster)))
cat(sprintf("== done: %d FAIL ==\n", nfail))
quit(status = if (nfail > 0) 1 else 0)

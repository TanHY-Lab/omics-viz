## =============================================================================
## 12_python_trajectory.py — 轨迹 / RNA 速率 / 扩散图（Python，R 模块的补充）
## 依赖： scanpy, scvelo；可选 cellrank
## -----------------------------------------------------------------------------
## R 模块覆盖统计/热图/克隆图；这里补 R 端不方便做的动力学可视化：
##   扩散图嵌入 → DPT 伪时序 → scVelo RNA 速率(网格箭头/流场) → CellRank 终末/起始态。
## 原始参考： panB Figure6_trajectory_analysis.ipynb；
##            panT w.step1.Figure2.CD8_Tex_velo.ipynb, Figure3.CD4_global_diffmap.ipynb,
##                 Figure3.CD4_Tfh_velo.ipynb
## =============================================================================
import numpy as np
import scanpy as sc
import scvelo as scv
import scipy.stats as ss
import matplotlib.pyplot as plt


# ---- 0. 全局图形参数 + 统一配色（所有图前先设一次）-------------------------
def setup_figure(figdir=".", dpi=160, fontsize=8):
    sc.settings.figdir = figdir
    sc.set_figure_params(dpi=dpi, color_map="viridis", fontsize=fontsize)
    scv.settings.figdir = figdir
    scv.settings.set_figure_params("scvelo", dpi=dpi, dpi_save=300)
    scv.settings.plot_prefix = ""          # 去掉 scVelo 默认文件名前缀


def set_palette(adata, key, color_map):
    """把外部色表写进 adata.uns，保证跨图配色一致（按 cat.categories 顺序）。
       color_map: dict {category: hexcolor}"""
    cats = adata.obs[key].cat.categories
    adata.uns[f"{key}_colors"] = [color_map[c] for c in cats]


# ---- 1. 扩散图嵌入（diffusion map）----------------------------------------
# 比 UMAP 更能保留分化轨迹的连续拓扑，是 DPT / velocity 投影的底图。
def diffmap_embedding(adata, color="meta.cluster", n_pcs=15, save=None):
    sc.pp.neighbors(adata, n_pcs=n_pcs)
    sc.tl.diffmap(adata, n_comps=10)
    sc.pl.embedding(adata, basis="diffmap", color=[color],
                    legend_loc="right margin", legend_fontsize=5, save=save)


# ---- 2. DPT 扩散伪时序 + 百分位归一化 -------------------------------------
# 以 DC1 极值细胞为根，算扩散伪时间；rank 归一到 0-1 便于跨样本比较。
def dpt_pseudotime(adata, save=None):
    adata.uns["iroot"] = int(np.argmax(adata.obsm["X_diffmap"][:, 1]))
    sc.tl.dpt(adata)
    adata.obs["dpt_order_perc"] = ss.rankdata(adata.obs["dpt_pseudotime"]) / adata.n_obs
    sc.pl.diffmap(adata, color="dpt_pseudotime", save=save)
    return adata.obs["dpt_order_perc"]


# ---- 3. RNA 速率：先算动力学，再画网格箭头 / 流场 --------------------------
# 需要 adata.layers["spliced"/"unspliced"]（来自 velocyto/loom）。
def compute_velocity(adata, n_jobs=20, mode="dynamical"):
    scv.pp.filter_and_normalize(adata, min_shared_counts=20, n_top_genes=2000)
    scv.pp.moments(adata, n_pcs=30, n_neighbors=30)
    if mode == "dynamical":
        scv.tl.recover_dynamics(adata, n_jobs=n_jobs)
    scv.tl.velocity(adata, mode=mode)
    scv.tl.velocity_graph(adata, n_jobs=n_jobs)


def velocity_grid(adata, basis="umap", color="meta.cluster", arrow_color="#D2691E",
                  density=0.6, save=None, xlim=None, ylim=None):
    """网格箭头矢量场。ax.set_aspect(1) 锁定纵横比是论文里的关键细节。"""
    fig, ax = plt.subplots()
    ax.set_aspect(1)
    scv.pl.velocity_embedding_grid(
        adata, basis=basis, color=color, arrow_size=2, arrow_length=2,
        arrow_color=arrow_color, alpha=0.05, density=density,
        legend_loc="right margin", legend_fontsize=5,
        xlim=xlim, ylim=ylim, ax=ax, show=False, save=save)


def velocity_stream(adata, basis="diffmap", color="meta.cluster", save=None):
    """流线图：比箭头更平滑地展示整体分化流向。"""
    scv.pl.velocity_embedding_stream(adata, basis=basis, color=color,
                                     smooth=0.8, min_mass=2.3,
                                     legend_fontsize=6, title="", save=save)


# ---- 4. 按 cancerType / patient 子集循环出同款速率图（分面式比较）---------
def velocity_per_subset(adata, group="cancerType", basis="umap", **kw):
    for g in adata.obs[group].unique():
        sub = adata[adata.obs[group] == g].copy()
        velocity_grid(sub, basis=basis, save=f".{group}_{g}.pdf", **kw)


# ---- 5. CellRank 终末态 / 起始态（验证速率方向、定位轨迹端点）-------------
def cellrank_states(adata, cluster_key="meta.cluster", basis="diffmap", save_prefix=""):
    import cellrank as cr
    cr.tl.terminal_states(adata, cluster_key=cluster_key,
                          estimator=cr.tl.estimators.CFLARE)
    cr.pl.terminal_states(adata, basis=basis, discrete=True, legend_loc="none",
                          save=f"{save_prefix}terminal.pdf")
    cr.tl.initial_states(adata, cluster_key=cluster_key,
                         estimator=cr.tl.estimators.CFLARE)
    cr.pl.initial_states(adata, basis=basis, discrete=True, legend_loc="none",
                         save=f"{save_prefix}initial.pdf")


# ---- 6. 细胞周期 PCA 诊断（速率分析前的质控：回归前后各画一次）------------
def cellcycle_pca(adata, s_genes, g2m_genes, cc_genes):
    sc.tl.score_genes_cell_cycle(adata, s_genes=s_genes, g2m_genes=g2m_genes)
    sc.pl.pca_scatter(sc.tl.pca(adata[:, cc_genes], copy=True), color="phase")  # 回归前
    sc.pp.regress_out(adata, ["S_score", "G2M_score"])
    sc.pp.scale(adata)
    sc.pl.pca_scatter(sc.tl.pca(adata[:, cc_genes], copy=True), color="phase")  # 回归后


# ---- 用法骨架 --------------------------------------------------------------
if False:
    setup_figure(figdir="out", dpi=160)
    set_palette(adata, "meta.cluster", {"c01": "#4169E1", "c02": "#008080"})
    diffmap_embedding(adata, color="meta.cluster", save=".global.pdf")
    dpt_pseudotime(adata, save=".dpt.pdf")
    compute_velocity(adata, mode="dynamical")
    velocity_grid(adata, basis="umap", color="meta.cluster",
                  xlim=[-10, 10], ylim=[-10, 10], save=".velo.pdf")
    velocity_stream(adata, basis="diffmap", save=".stream.pdf")
    cellrank_states(adata, cluster_key="meta.cluster", save_prefix="S6C.")

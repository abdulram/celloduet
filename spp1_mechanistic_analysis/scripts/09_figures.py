"""Figures 1-8 (PDF + PNG) with underlying plotting tables in figures/plot_data/.
Palette: NTC = categorical slot 1 (blue #257de0), Spp1-siRNA = slot 2 (orange #f47230); effect sizes use a
diverging blue (lower in Spp1-siRNA) <-> gray <-> red (higher in Spp1-siRNA) map. Positive log2FC/NES = higher in Spp1-siRNA."""
import json, os, sys, textwrap
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from matplotlib.lines import Line2D
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.edgecolor": "#666666", "axes.linewidth": 0.6, "xtick.color": "#444444", "ytick.color": "#444444",
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6, "legend.frameon": False, "pdf.fonttype": 42})
TXT, TXT2, GRID = "#191919", "#666666", "#e6e6e6"
NTC_C, SPP_C = "#257de0", "#f47230"
DIV = LinearSegmentedColormap.from_list("div", ["#0e3d7e", "#2370cd", "#84b9f3", "#efefef", "#f4a3a3", "#ec4647", "#9e1a1b"])
GRAY = "#9c9c9c"
PD = P("figures/plot_data/x").rsplit("/", 1)[0]
def save_table(df, name): df.to_csv(os.path.join(PD, name + ".tsv"), sep="\t", index=False)
def panel(ax, l): ax.text(-0.14, 1.06, l, transform=ax.transAxes, fontsize=11, fontweight="bold", color=TXT, va="bottom")
def wrap(s, w=48): return "\n".join(textwrap.wrap(s, w))

de = pd.read_csv(P("results/differential_expression/complete_differential_expression.tsv"), sep="\t", low_memory=False)
de = de[de.stat.notna()].copy()
de["gene_name"] = de.gene_name.fillna(de.gene_id)
ann, cnt, cpm = load_matrix()

# =============================================================== Figure 1
def fig1():
    pcs = pd.read_csv(P("results/differential_expression/pca_CD11b_log2cpm_top1000.tsv"), sep="\t", index_col=0)
    ve = pd.read_csv(P("results/differential_expression/pca_CD11b_variance_explained.tsv"), sep="\t", index_col=0).iloc[:, 0]
    cor = pd.read_csv(P("results/differential_expression/sample_correlation_CD11b_pearson_log2cpm.tsv"), sep="\t", index_col=0)
    qc = pd.read_csv(P("results/differential_expression/qc_metric_vs_treatment_CD11b.tsv"), sep="\t")
    pur = pd.read_csv(P("results/microglial_states/purity_marker_panels_per_sample.tsv"), sep="\t")
    fig = plt.figure(figsize=(7.2, 8.6))
    gsp = fig.add_gridspec(3, 3, hspace=0.62, wspace=0.85, top=0.93)
    lab = {s: f"{'NTC' if GROUP[s]=='NTC' else 'Spp1'}-{(CD11B.index(s)%3)+1}" for s in CD11B}
    # a PCA
    ax = fig.add_subplot(gsp[0, 0])
    for g, c in [("NTC", NTC_C), ("Spp1", SPP_C)]:
        x = pcs[pcs.treatment == g]
        ax.scatter(x.PC1, x.PC2, s=46, color=c, edgecolor="white", linewidth=1.2, label="NTC siRNA" if g == "NTC" else "Spp1 siRNA", zorder=3)
    for s, r in pcs.iterrows(): ax.annotate(lab[s], (r.PC1, r.PC2), xytext=(4, 3), textcoords="offset points", fontsize=6.5, color=TXT2)
    ax.set_xlabel(f"PC1 ({ve['PC1']*100:.0f}%)"); ax.set_ylabel(f"PC2 ({ve['PC2']*100:.0f}%)"); ax.set_title("PCA, top 1,000 genes", loc="left")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=2, fontsize=7, handletextpad=0.2); panel(ax, "a")
    save_table(pcs.reset_index(), "fig1a_pca")
    # b correlation
    ax = fig.add_subplot(gsp[0, 1])
    im = ax.imshow(cor.values, cmap=LinearSegmentedColormap.from_list("seq", ["#cce3fd", "#519ced", "#0e3d7e"]), vmin=cor.values[np.triu_indices(6, 1)].min(), vmax=cor.values[np.triu_indices(6, 1)].max())
    ax.set_xticks(range(6)); ax.set_yticks(range(6)); ax.set_xticklabels([lab[s] for s in CD11B], rotation=90, fontsize=6.5); ax.set_yticklabels([lab[s] for s in CD11B], fontsize=6.5)
    for sp in ax.spines.values(): sp.set_visible(False)
    cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04); cb.ax.tick_params(labelsize=6); cb.ax.set_title("r", fontsize=7)
    ax.set_title("Sample correlation", loc="left"); panel(ax, "b")
    save_table(cor.reset_index(), "fig1b_correlation")
    # c Spp1
    ax = fig.add_subplot(gsp[0, 2])
    gid = ann.index[ann.gene_name == "Spp1"][0]
    v = cpm.loc[gid, CD11B]
    for i, (g, c) in enumerate([("NTC", NTC_C), ("Spp1", SPP_C)]):
        vals = v[[s for s in CD11B if GROUP[s] == g]]
        ax.scatter(np.full(3, i) + np.array([-0.08, 0, 0.08]), vals, s=40, color=c, edgecolor="white", linewidth=1.2, zorder=3)
        ax.hlines(vals.mean(), i - 0.25, i + 0.25, color=TXT, linewidth=1)
    r = de[de.gene_name == "Spp1"].iloc[0]
    ax.set_xticks([0, 1]); ax.set_xticklabels(["NTC", "Spp1 siRNA"]); ax.set_xlim(-0.6, 1.6); ax.set_ylim(0, v.max() * 1.25)
    ax.set_ylabel("Spp1 (CPM)"); ax.set_title("Spp1 knockdown", loc="left")
    ax.text(0.5, 0.97, f"log2FC {r.log2FC:.2f} (−{(1-2**r.log2FC)*100:.0f}%)\npadj = {r.padj:.1e}", transform=ax.transAxes, ha="center", va="top", fontsize=6.5, color=TXT)
    panel(ax, "c"); save_table(pd.DataFrame({"sample": CD11B, "group": [GROUP[s] for s in CD11B], "Spp1_cpm": v.values}), "fig1c_spp1")
    # d QC separation
    ax = fig.add_subplot(gsp[1, 0])
    met = qc.set_index("metric").loc[["pct_unmapped", "pct_assigned_of_unique"]]
    for j, (m, r) in enumerate(met.iterrows()):
        nv = np.array(r.NTC_values.split(";"), float); sv = np.array(r.Spp1_values.split(";"), float)
        allv = np.r_[nv, sv]; z = (allv - allv.mean()) / allv.std()
        ax.scatter(np.full(3, j - 0.12), z[:3], color=NTC_C, s=30, edgecolor="white", zorder=3); ax.scatter(np.full(3, j + 0.12), z[3:], color=SPP_C, s=30, edgecolor="white", zorder=3)
    ax.set_xticks([0, 1]); ax.set_xticklabels(["% unmapped", "% assigned\nof unique"]); ax.set_ylabel("z-score across 6 libraries")
    ax.axhline(0, color=GRID, lw=0.8, zorder=0); ax.set_title("Library quality tracks arm", loc="left"); panel(ax, "d")
    save_table(met.reset_index(), "fig1d_qc")
    # e carry-over panels
    ax = fig.add_subplot(gsp[1, 1:])
    pn = ["CT_astrocyte", "CT_oligodendrocyte", "CT_OPC", "CT_neuron", "CT_endothelial", "CT_pericyte_fibroblast", "ST_BAM", "CT_monocyte", "CT_neutrophil"]
    nice = ["Astrocyte", "Oligodendrocyte", "OPC", "Neuron", "Endothelial", "Pericyte/fibro", "BAM", "Monocyte", "Neutrophil"]
    pc = pur[(pur.fraction == "CD11b") & pur.panel.isin(pn)].copy()
    base = pc[pc.treatment == "NTC"].groupby("panel").cpm_sum.mean()
    pc["rel"] = np.log2(pc.cpm_sum / pc.panel.map(base))
    for i, p in enumerate(pn):
        x = pc[pc.panel == p]
        ax.scatter(np.full(3, i - 0.13), x[x.treatment == "NTC"].rel, color=NTC_C, s=22, edgecolor="white", zorder=3)
        ax.scatter(np.full(3, i + 0.13), x[x.treatment == "Spp1"].rel, color=SPP_C, s=22, edgecolor="white", zorder=3)
    ax.axhline(0, color=GRID, lw=0.8, zorder=0); ax.set_xticks(range(len(pn))); ax.set_xticklabels(nice, rotation=35, ha="right")
    ax.set_ylabel("log2 marker CPM vs NTC mean"); ax.set_title("Non-microglial carry-over is higher in Spp1-siRNA sorts", loc="left"); panel(ax, "e")
    save_table(pc, "fig1e_carryover")
    # f MA, g volcano
    flag = de.microglia_intrinsic != True
    for k, (pl, nm) in enumerate([("f", "MA"), ("g", "volcano")]):
        ax = fig.add_subplot(gsp[2, k if k == 0 else 1])
        sig = de.padj < 0.05
        x = np.log10(de.baseMean) if nm == "MA" else de.log2FC
        y = de.log2FC if nm == "MA" else -np.log10(de.pvalue)
        ax.scatter(x[~sig], y[~sig], s=2, color="#c8c8c8", rasterized=True, linewidth=0)
        ax.scatter(x[sig & flag], y[sig & flag], s=8, color=GRAY, marker="^", linewidth=0, label="FDR<0.05, carry-over/non-intrinsic")
        ax.scatter(x[sig & ~flag & (de.log2FC > 0)], y[sig & ~flag & (de.log2FC > 0)], s=10, color="#ec4647", linewidth=0, label="FDR<0.05, intrinsic, higher")
        ax.scatter(x[sig & ~flag & (de.log2FC < 0)], y[sig & ~flag & (de.log2FC < 0)], s=10, color="#2370cd", linewidth=0, label="FDR<0.05, intrinsic, lower")
        offs = {"Spp1": (4, -8), "Ch25h": (-30, -12), "Gpr37l1": (4, 2), "Fabp5": (6, -10)} if nm == "MA" else {"Spp1": (4, 2), "Ch25h": (-34, 6), "Gpr37l1": (4, 2), "Fabp5": (-34, -12)}
        for g, o in offs.items():
            rr = de[de.gene_name == g].iloc[0]
            xy = (np.log10(rr.baseMean) if nm == "MA" else rr.log2FC, rr.log2FC if nm == "MA" else -np.log10(rr.pvalue))
            ax.annotate(g, xy, fontsize=6.5, color=TXT, xytext=o, textcoords="offset points", arrowprops=dict(arrowstyle="-", color=TXT2, lw=0.5))
        if nm == "MA": ax.axhline(0, color=GRID, lw=0.8, zorder=0); ax.set_xlabel("log10 mean normalized count"); ax.set_ylabel("log2FC (Spp1 siRNA / NTC)")
        else: ax.axvline(0, color=GRID, lw=0.8, zorder=0); ax.set_xlabel("log2FC (Spp1 siRNA / NTC)"); ax.set_ylabel("−log10 p")
        ax.set_title("MA plot" if nm == "MA" else "Volcano", loc="left"); panel(ax, pl)
        if nm == "volcano": ax.legend(loc="upper left", bbox_to_anchor=(1.02, 1.0), fontsize=6.5, markerscale=1.5)
    save_table(de[["gene_id", "gene_name", "baseMean", "log2FC", "pvalue", "padj", "microglia_intrinsic"]], "fig1fg_ma_volcano")
    fig.suptitle("Figure 1. Dataset overview: CD11b⁺ microglia, Spp1 L2-siRNA vs NTC (5xFAD, n = 3 vs 3)", x=0.02, ha="left", fontsize=10, fontweight="bold", y=0.995)
    savefig(fig, "Figure1_dataset_overview"); plt.close(fig)

# heatmap of normalized expression (supplementary to Fig 1)
def fig1s():
    vst = pd.read_csv(P("results/differential_expression/vst_CD11b.tsv"), sep="\t", index_col=0); vst.columns = [c.lstrip("X") for c in vst.columns]
    top = de.sort_values("pvalue").head(60)
    m = vst.loc[top.gene_id, CD11B]; z = m.sub(m.mean(1), axis=0).div(m.std(1), axis=0)
    fig, ax = plt.subplots(figsize=(4.2, 9))
    im = ax.imshow(z.values, cmap=DIV, norm=TwoSlopeNorm(0, -2, 2), aspect="auto")
    ax.set_yticks(range(len(top))); ax.set_yticklabels([f"{g}{'' if i==True else ' †'}" for g, i in zip(top.gene_name, top.microglia_intrinsic)], fontsize=5.5)
    ax.set_xticks(range(6)); ax.set_xticklabels(["NTC-1", "NTC-2", "NTC-3", "Spp1-1", "Spp1-2", "Spp1-3"], rotation=90)
    ax.axvline(2.5, color="white", lw=2)
    cb = fig.colorbar(im, ax=ax, fraction=0.05, pad=0.03); cb.set_label("row z-score (VST)")
    ax.set_title("Top 60 genes by p-value\n† = carry-over / non-intrinsic", loc="left", fontsize=8)
    for sp in ax.spines.values(): sp.set_visible(False)
    savefig(fig, "FigureS1_top_genes_heatmap"); plt.close(fig)
    save_table(z.assign(gene=top.gene_name.values).reset_index(), "figS1_heatmap")

if __name__ == "__main__":
    which = sys.argv[1:] or ["1"]
    if "1" in which: fig1(); fig1s()

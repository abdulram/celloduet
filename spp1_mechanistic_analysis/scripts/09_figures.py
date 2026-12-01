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
def panel(ax, l, x=-0.14, y=1.06): ax.text(x, y, l, transform=ax.transAxes, fontsize=11, fontweight="bold", color=TXT, va="bottom")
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
    cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04); cb.ax.tick_params(labelsize=6); cb.ax.set_title("r", fontsize=6.5, pad=3)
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


HE = pd.read_csv(P("results/hypothesis_enrichment/hypothesis_enrichment.tsv"), sep="\t")
GL = pd.read_csv(P("results/global_enrichment/global_pathway_enrichment.tsv"), sep="\t")
def slog(p, d): return -np.log10(np.clip(p, 1e-4, 1)) * (1 if d in ("Up", "up") else -1)
def nes_color(v): return DIV(TwoSlopeNorm(0, -2.5, 2.5)(np.clip(v, -2.5, 2.5)))

def dotrows(ax, labels, nes_all, nes_int, pvals, star):
    y = np.arange(len(labels))[::-1]
    ax.axvline(0, color=GRID, lw=0.8, zorder=0)
    for yi, a, b in zip(y, nes_all, nes_int):
        if np.isfinite(b): ax.plot([a, b], [yi, yi], color="#d0d0d0", lw=0.8, zorder=1)
    sz = 12 + 40 * np.clip(-np.log10(np.clip(pvals, 1e-4, 1)), 0, 3.5) / 3.5
    ax.scatter(nes_all, y, s=sz, c=[nes_color(v) for v in nes_all], edgecolor="white", linewidth=0.8, zorder=3)
    ax.scatter(nes_int, y, s=22, facecolor="none", edgecolor=TXT2, linewidth=0.8, zorder=4)
    for yi, a, st in zip(y, nes_all, star):
        if st: ax.text(max(a, 0) + 0.12 if a >= 0 else min(a, 0) - 0.12, yi, "†", ha="left" if a >= 0 else "right", va="center", fontsize=7, color=TXT)
    ax.set_yticks(y); ax.set_yticklabels(labels, fontsize=6.3); ax.set_xlabel("NES (preranked GSEA; + = higher in Spp1 siRNA)")
    ax.set_xlim(-3.1, 3.1)

def nes_legend(fig, x=0.02, y=0.012):
    h = [Line2D([], [], marker="o", ls="", color=GRAY, markeredgecolor="white", markersize=6, label="all tested genes (size ∝ −log10 p)"),
         Line2D([], [], marker="o", ls="", markerfacecolor="none", markeredgecolor=TXT2, markersize=5, label="microglia-intrinsic genes only"),
         Line2D([], [], marker="$†$", ls="", color=TXT, markersize=6, label="sample-level camera p < 0.05")]
    fig.legend(handles=h, loc="lower left", bbox_to_anchor=(x, y), ncol=3, fontsize=6.8)

# =============================================================== Figure 2
def fig2():
    fig = plt.figure(figsize=(7.4, 9.6)); gsp = fig.add_gridspec(1, 2, wspace=1.35, left=0.27, right=0.98, top=0.88, bottom=0.11)
    h = GL[GL.database == "Hallmark_v7.0"].sort_values("NES", ascending=False)
    ax = fig.add_subplot(gsp[0, 0])
    dotrows(ax, [x.replace("HALLMARK_", "").replace("_", " ").title() for x in h.pathway], h.NES.values, h.NES_intrinsic.values, h.pval.values, (h.camera_p < 0.05).values)
    ax.set_title("MSigDB Hallmark v7.0 (all 49)", loc="left"); panel(ax, "a")
    # b: GO BP / CC / WikiPathways, top by intrinsic NES, de-duplicated
    rows = []
    sets = {}
    for f in ["GO_BP_mouse_ensembl.gmt", "GO_CC_mouse_ensembl.gmt", "WikiPathways_mouse_ensembl.gmt"]:
        for l in open(P("gene_sets/global", f)):
            q = l.rstrip("\n").split("\t"); sets[q[0]] = set(q[2:])
    g = GL[GL.database.isin(["GO_BP", "GO_CC", "WikiPathways_mouse"]) & GL.NES_intrinsic.notna()]
    for sign in [-1, 1]:
        cand = g[np.sign(g.NES_intrinsic) == sign].sort_values("NES_intrinsic", ascending=(sign < 0))
        kept = []
        for r in cand.itertuples():
            if r.fdr_gseapy_intrinsic >= 0.05: continue
            if all(len(sets[r.pathway] & sets[k]) / len(sets[r.pathway] | sets[k]) < 0.35 for k in kept): kept.append(r.pathway)
            if len(kept) == 14: break
        rows += kept
    sel = g.set_index("pathway").loc[rows].sort_values("NES_intrinsic", ascending=False)
    lab = [("GO:" if d.startswith("GO") else "WP: ") + (d.split(" | ")[1] if " | " in d else d) for d, d0 in zip(sel.description, sel.database)]
    lab = [wrap(x.replace("GO:", "GO-" + db.split("_")[1] + ": ") if x.startswith("GO:") else x, 52) for x, db in zip(lab, sel.database)]
    ax = fig.add_subplot(gsp[0, 1])
    dotrows(ax, lab, sel.NES.values, sel.NES_intrinsic.values, sel.pval.values, (sel.camera_p < 0.05).values)
    ax.set_title("GO BP/CC and WikiPathways: top terms\nby intrinsic-gene NES (FDR<0.05, de-duplicated)", loc="left"); panel(ax, "b")
    nes_legend(fig)
    fig.text(0.02, 0.045, "Preranked GSEA uses gene permutation and is anti-conservative here: camera (sample-level, inter-gene correlation estimated) gives no term with FDR < 0.05.", fontsize=6.5, color=TXT2)
    fig.suptitle("Figure 2. Global pathway landscape (DESeq2 Wald-statistic ranking)", x=0.02, y=0.985, ha="left", fontsize=10, fontweight="bold")
    savefig(fig, "Figure2_global_pathway_landscape"); plt.close(fig)
    save_table(h, "fig2a_hallmark"); save_table(sel.reset_index(), "fig2b_go_wp")

# =============================================================== Figure 3
def fig3():
    H = HE[HE.hypothesis.isin([f"H{i}" for i in range(1, 10)] + ["AMY"])].copy()
    H = H[H.n_tested >= 3]
    H["cam"] = [slog(p, d) for p, d in zip(H.camera_p, H.camera_direction)]
    H["fry"] = [slog(p, d) for p, d in zip(H.fry_p, H.fry_direction)]
    H["rst"] = [slog(p, d) for p, d in zip(H.roast_p, H.fry_direction)]
    cols = [("gsea_NES", "NES\nall"), ("gsea_NES_intrinsic", "NES\nintr."), ("cam", "cam-\nera"), ("fry", "fry"), ("rst", "roast")]
    order = [f"H{i}" for i in range(1, 10)] + ["AMY"]
    H["o"] = H.hypothesis.map({h: i for i, h in enumerate(order)})
    H = H.sort_values(["o"], kind="stable")
    halves = [H[H.o <= 3], H[H.o > 3]]
    fig, axs = plt.subplots(1, 2, figsize=(7.4, 11.6), gridspec_kw=dict(wspace=1.55, left=0.30, right=0.985, top=0.905, bottom=0.07))
    for ax, d, pl in zip(axs, halves, "ab"):
        M = np.column_stack([np.clip(d[c].astype(float).values, -2.5, 2.5) for c, _ in cols])
        cm = DIV.copy(); cm.set_bad("#d9d9d9")
        im = ax.imshow(np.ma.masked_invalid(M), cmap=cm, norm=TwoSlopeNorm(0, -2.5, 2.5), aspect="auto", interpolation="nearest")
        ax.set_xticks(range(len(cols))); ax.set_xticklabels([c[1] for c in cols], fontsize=6.3); ax.xaxis.tick_top()
        ax.set_yticks(range(len(d))); ax.set_yticklabels([f"{m}  [{e}]" for m, e in zip(d.module, d.evidence_class)], fontsize=5.4)
        for i, r in enumerate(d.itertuples()):
            if r.gsea_FDR_family < 0.05: ax.text(0, i, "*", ha="center", va="center", fontsize=7, color="white" if abs(r.gsea_NES) > 1.8 else TXT)
            if np.isfinite(r.gsea_FDR_family_intrinsic) and r.gsea_FDR_family_intrinsic < 0.05: ax.text(1, i, "*", ha="center", va="center", fontsize=7, color="white" if abs(r.gsea_NES_intrinsic) > 1.8 else TXT)
            for j, (pc, dc) in enumerate([("camera_FDR_family", 2), ("fry_FDR_family", 3), ("roast_FDR_family", 4)]):
                if getattr(r, pc) < 0.05: ax.text(dc, i, "*", ha="center", va="center", fontsize=7, color=TXT)
        prev = None
        for i, h in enumerate(d.hypothesis):
            if prev is not None and h != prev: ax.axhline(i - 0.5, color="white", lw=2.2)
            prev = h
        ax.set_xticks(np.arange(-0.5, len(cols)), minor=True); ax.tick_params(which="minor", length=0)
        for sp in ax.spines.values(): sp.set_visible(False)
        panel(ax, pl, x=-1.2, y=1.035)
    cax = fig.add_axes([0.30, 0.035, 0.3, 0.012]); cb = fig.colorbar(im, cax=cax, orientation="horizontal")
    cb.set_label("NES, or signed −log10 p (sample-level tests); blue = lower, red = higher in Spp1 siRNA", fontsize=6.5); cb.ax.tick_params(labelsize=6)
    fig.text(0.63, 0.03, "* family-wise BH FDR < 0.05 (H1–H9 + AMY family)\n[A–D] evidence class (frozen before enrichment)\ngray = fewer than 3 microglia-intrinsic genes", fontsize=6.5, color=TXT2)
    fig.suptitle("Figure 3. SPP1 mechanistic hypothesis landscape (frozen modules H1–H9, Model E)", x=0.02, y=0.99, ha="left", fontsize=10, fontweight="bold")
    savefig(fig, "Figure3_hypothesis_landscape"); plt.close(fig)
    save_table(H.drop(columns=["o"]), "fig3_hypothesis_heatmap")

# =============================================================== Figure 4
def fig4():
    PP = pd.read_csv(P("results/spp1_interactome/proximal_spp1_partner_expression.tsv"), sep="\t").set_index("gene")
    fig, ax = plt.subplots(figsize=(7.4, 6.4)); ax.set_xlim(-1.25, 1.25); ax.set_ylim(-1.12, 1.12); ax.axis("off"); fig.subplots_adjust(bottom=0.16, top=0.93, left=0.02, right=0.98)
    pos = {"Spp1": (0, 0)}
    ext = ["Itgav", "Itgb3", "Itgb5", "Itgb1", "Itga4", "Itga5", "Itga9", "Itgb7", "Cd44"]
    intr = ["Myd88", "Irak1", "Traf2", "Traf3", "Syk", "Pik3r1", "Vim", "Bcl6", "Epas1", "Trp53"]
    for i, g in enumerate(ext): a = np.pi / 2 + np.pi * (i + 0.5) / len(ext); pos[g] = (0.5 * np.cos(a), 0.55 * np.sin(a))
    for i, g in enumerate(intr): a = np.pi / 2 - np.pi * (i + 0.5) / len(intr); pos[g] = (0.5 * np.cos(a), 0.55 * np.sin(a))
    mods = {"Integrin-FAK/Src": ("H1_integrin_FAK_Src_downstream", ["Itgav", "Itgb3", "Itgb1"]), "Focal adhesion": ("H4_focal_adhesion_structural", ["Itgb5", "Itga5"]),
            "CD44-hyaluronan": ("H7_CD44_hyaluronan", ["Cd44"]), "Chemotaxis receptors": ("H4_migration_chemotaxis_receptors", ["Itga4", "Itga9", "Itgb7"]),
            "MyD88-IRAK-TRAF6-IKK": ("H5_MyD88_IRAK_TRAF6_TAK1_IKK", ["Myd88", "Irak1"]), "NF-κB targets": ("TF_NFKB_RELA_targets", ["Myd88", "Traf2"]),
            "TRAF3-IRF / ISG": ("H6_ISG_footprint", ["Traf3"]), "TREM2-TYROBP-SYK": ("H1_TREM2_TYROBP_ITAM_proximal", ["Syk"]),
            "TREM2-dep. DAM targets": ("H1_TREM2_dependent_DAM_targets_noSpp1", ["Syk"]), "Class I PI3K-AKT": ("H1_class_I_PI3K_AKT", ["Pik3r1"]),
            "Vimentin / IF": ("H9_vimentin_intermediate_filaments", ["Vim"]), "BCL6 module": ("H9_BCL6_corepressor", ["Bcl6"]),
            "HIF targets": ("TF_HIF1A_targets", ["Epas1"]), "p53 targets": ("H9_p53_target_footprint", ["Trp53"])}
    he = HE.set_index("module")
    mpos = {}
    for k, (m, src) in mods.items():
        x0, y0 = np.mean([pos[s][0] for s in src]), np.mean([pos[s][1] for s in src]); r = np.hypot(x0, y0); mpos[k] = (x0 / r * 0.98, y0 / r * 0.98)
    # spread module nodes vertically to avoid overlap
    for side in [-1, 1]:
        ks = sorted([k for k in mpos if np.sign(mpos[k][0]) == side], key=lambda k: -mpos[k][1])
        ys = np.linspace(0.92, -0.95, len(ks))
        for k, yv in zip(ks, ys): mpos[k] = (side * (0.98 - 0.16 * abs(yv)), yv)
    doc = {"Itgav", "Itgb3", "Itgb5", "Itgb1", "Itga4", "Itga5", "Itga9", "Itgb7", "Cd44", "Myd88", "Traf3", "Pik3r1", "Bcl6"}
    for g in ext + intr:
        ax.plot(*zip(pos["Spp1"], pos[g]), color=TXT2, lw=0.9, ls="-" if g in doc else (0, (3, 2)), zorder=1)
    for k, (m, src) in mods.items():
        for s in src: ax.plot(*zip(pos[s], mpos[k]), color="#c8c8c8", lw=0.7, ls=(0, (1, 1.5)), zorder=1)
    norm = TwoSlopeNorm(0, -1, 1)
    for g in ext + intr + ["Spp1"]:
        r = PP.loc[g]; v = r.log2FC if np.isfinite(r.log2FC) else 0
        ax.scatter(*pos[g], s=520 if g == "Spp1" else 300, color=DIV(norm(np.clip(v, -1, 1))), edgecolor=TXT if (np.isfinite(r.padj) and r.padj < 0.05) else "white", linewidth=1.6, zorder=3,
                   marker="o" if g in ext + ["Spp1"] else "s")
        ax.text(pos[g][0], pos[g][1], g, ha="center", va="center", fontsize=6.2 if g != "Spp1" else 7, fontweight="bold" if g == "Spp1" else None, color="white" if abs(v) > 0.6 else TXT, zorder=4)
    for k, (m, src) in mods.items():
        x = he.loc[m]; xx, yy = mpos[k]
        ax.add_patch(FancyBboxPatch((xx - 0.235, yy - 0.05), 0.47, 0.1, boxstyle="round,pad=0.005,rounding_size=0.02", fc=nes_color(x.gsea_NES), ec="white", lw=1, zorder=2))
        tc = "white" if abs(x.gsea_NES) > 1.4 else TXT
        ax.text(xx, yy + 0.012, k, ha="center", va="center", fontsize=5.8, color=tc, zorder=3)
        ax.text(xx, yy - 0.023, f"NES {x.gsea_NES:+.1f} · camera p {x.camera_p:.2f}", ha="center", va="center", fontsize=5, color=tc, zorder=3)
    ax.text(-0.62, 1.06, "Extracellular SPP1 receptors (circles)", ha="center", fontsize=7.5, color=TXT, fontweight="bold")
    ax.text(0.62, 1.06, "Intracellular SPP1 partners (squares)", ha="center", fontsize=7.5, color=TXT, fontweight="bold")
    h = [Line2D([], [], color=TXT2, lw=1, label="documented interaction (non-CNS context)"), Line2D([], [], color=TXT2, lw=1, ls=(0, (3, 2)), label="reported in brief / weaker evidence"),
         Line2D([], [], color="#c8c8c8", lw=1, ls=(0, (1, 1.5)), label="partner → downstream module (not a physical link)"),
         Line2D([], [], marker="o", ls="", markerfacecolor="white", markeredgecolor=TXT, markeredgewidth=1.6, markersize=8, label="gene padj < 0.05")]
    ax.legend(handles=h, loc="lower center", bbox_to_anchor=(0.5, -0.085), ncol=2, fontsize=6.5)
    cax = fig.add_axes([0.40, 0.055, 0.2, 0.012]); cb = fig.colorbar(plt.cm.ScalarMappable(norm=TwoSlopeNorm(0, -1, 1), cmap=DIV), cax=cax, orientation="horizontal")
    cb.ax.set_title("gene log2FC (nodes) · module NES/2.5 (boxes)", fontsize=6); cb.ax.tick_params(labelsize=5.5)
    fig.suptitle("Figure 4. Proximal SPP1 interactome: partner expression and downstream modules", x=0.02, ha="left", fontsize=10, fontweight="bold")
    fig.text(0.02, 0.005, "No interaction shown here has been established in AD microglia. Partner mRNA levels do not report SPP1 binding or protein activity.", fontsize=6.3, color=TXT2)
    savefig(fig, "Figure4_spp1_interactome"); plt.close(fig)
    save_table(PP.reset_index(), "fig4_partners")

# =============================================================== Figure 5
def fig5():
    LT = pd.read_csv(P("results/lipid_metabolism/lipid_metabolism_modules.tsv"), sep="\t")
    LT = LT[LT.n_tested >= 3]
    fig = plt.figure(figsize=(7.4, 9.4)); gsp = fig.add_gridspec(1, 2, width_ratios=[1.05, 1], wspace=0.95, left=0.29, right=0.98, top=0.89, bottom=0.11)
    ax = fig.add_subplot(gsp[0, 0])
    lab = [f"{c} · {m.split('_', 1)[1].replace('_', ' ')}" for c, m in zip(LT.lipid_category, LT.module)]
    he = HE.set_index("module")
    dotrows(ax, [wrap(x, 46) for x in lab][::-1][::-1], LT.gsea_NES.values, LT.module.map(he.gsea_NES_intrinsic).values, LT.gsea_p.values, (LT.camera_p < 0.05).values)
    ax.set_yticklabels([wrap(x, 46) for x in lab], fontsize=5.6)
    y = np.arange(len(LT))[::-1]; prev = None
    for yi, c in zip(y, LT.lipid_category):
        if prev is not None and c != prev: ax.axhline(yi + 0.5, color=GRID, lw=0.6)
        prev = c
    ax.set_title("Lipid modules by metabolic process", loc="left"); panel(ax, "a")
    # b gene-level
    genes = [("cholesterol synthesis", ["Hmgcr", "Hmgcs1", "Fdps", "Cyp51", "Sc5d", "Insig1", "Ldlr", "Srebf2"]), ("oxysterol", ["Ch25h", "Cyp27a1", "Cyp7b1"]),
             ("efflux / APOE", ["Apoe", "Abca1", "Abcg1", "Pltp", "Clu"]), ("storage / LD", ["Soat1", "Plin2", "Nceh1", "Pnpla2", "Mgll", "G0s2"]),
             ("FA / DAM-lipid", ["Fabp5", "Lpl", "Acsl1", "Cd36", "Gpnmb", "Igf1"]), ("lysosomal lipid", ["Lipa", "Npc1", "Npc2", "Grn", "Psap"]),
             ("peroxidation", ["Acsl4", "Alox5", "Gpx4", "Slc7a11"])]
    rows = []
    for c, gl in genes:
        for g in gl:
            r = de[de.gene_name == g]
            if len(r): r = r.iloc[0]; rows.append(dict(category=c, gene=g, log2FC=r.log2FC, lo=r.CI95_low, hi=r.CI95_high, p=r.pvalue, padj=r.padj, intr=r.microglia_intrinsic))
    G = pd.DataFrame(rows)
    ax = fig.add_subplot(gsp[0, 1]); yy = np.arange(len(G))[::-1]
    ax.axvline(0, color=GRID, lw=0.8, zorder=0)
    ax.hlines(yy, G.lo, G.hi, color="#c8c8c8", lw=1.2, zorder=1)
    ax.scatter(G.log2FC, yy, s=22, c=[DIV(TwoSlopeNorm(0, -1, 1)(np.clip(v, -1, 1))) for v in G.log2FC], edgecolor=[TXT if q < 0.05 else "white" for q in G.padj.fillna(1)], linewidth=1, zorder=3)
    ax.set_yticks(yy); ax.set_yticklabels([f"{g}{'' if i == True else ' †'}" for g, i in zip(G.gene, G.intr)], fontsize=6)
    prev = None
    for yi, c in zip(yy, G.category):
        if c != prev: ax.text(1.02, yi, c, transform=ax.get_yaxis_transform(), fontsize=6, color=TXT2, va="center")
        if prev is not None and c != prev: ax.axhline(yi + 0.5, color=GRID, lw=0.6)
        prev = c
    ax.set_xlabel("log2FC ± 95% CI (Spp1 siRNA / NTC)"); ax.set_title("Key genes", loc="left"); panel(ax, "b")
    nes_legend(fig)
    fig.text(0.02, 0.045, "b: dark ring = padj < 0.05; † = not microglia-intrinsic (carry-over-sensitive). Transcript levels do not report lipid amounts or flux.", fontsize=6.3, color=TXT2)
    fig.suptitle("Figure 5. Lipid-metabolism landscape", x=0.02, y=0.985, ha="left", fontsize=10, fontweight="bold")
    savefig(fig, "Figure5_lipid_landscape"); plt.close(fig)
    save_table(LT, "fig5a_lipid_modules"); save_table(G, "fig5b_lipid_genes")

# =============================================================== Figure 6
def fig6():
    AT = pd.read_csv(P("results/amyloid_models/amyloid_handling_modules.tsv"), sep="\t")
    names = {"A_enhanced_uptake": "A  Enhanced uptake", "B_post_uptake_degradation": "B  Post-uptake degradation", "C_compaction_barrier": "C  Compaction / barrier",
             "D_nucleation_aggregation": "D  Nucleation / aggregation", "E_reduced_production": "E  Reduced production (microglial genes only)",
             "F_extracellular_clearance": "F  Extracellular clearance", "G_substrate_preference": "G  Substrate preference"}
    he = HE.set_index("module")
    fig, ax = plt.subplots(figsize=(7.4, 9.8)); fig.subplots_adjust(left=0.42, right=0.97, top=0.94, bottom=0.08)
    labs, a, b, p, st, groups = [], [], [], [], [], []
    for mdl in names:
        x = AT[AT.model == mdl]
        labs.append(""); a.append(np.nan); b.append(np.nan); p.append(1.0); st.append(False); groups.append("HDR:" + mdl)
        for r in x.itertuples():
            labs.append(r.module); a.append(r.gsea_NES); b.append(he.loc[r.module, "gsea_NES_intrinsic"]); p.append(r.gsea_p); st.append(r.camera_p < 0.05 or r.fry_p < 0.05); groups.append(mdl)
    dotrows(ax, labs, np.array(a), np.array(b), np.array(p), st)
    y = np.arange(len(labs))[::-1]
    for yi, g in zip(y, groups):
        if g.startswith("HDR:"):
            ax.text(-0.72, yi, names[g[4:]], transform=ax.get_yaxis_transform(), fontsize=7.2, fontweight="bold", color=TXT, va="center")
            if yi < len(labs) - 1: ax.axhline(yi + 0.5, color=GRID, lw=0.8)
    ax.set_yticklabels(labs, fontsize=6)
    nes_legend(fig); fig.legends[-1].get_texts()[2].set_text("camera or fry p < 0.05 (sample-level)")
    fig.suptitle("Figure 6. Amyloid-handling landscape: Models A–G kept separate", x=0.02, ha="left", fontsize=10, fontweight="bold")
    savefig(fig, "Figure6_amyloid_handling"); plt.close(fig)
    save_table(AT, "fig6_amyloid_modules")

# =============================================================== Figure 7
def fig7():
    PS = pd.read_csv(P("results/literature_signatures/published_signature_comparison.tsv"), sep="\t")
    PS = PS[PS.gsea_NES.notna()].copy()
    he = HE.set_index("module")
    PS["NES_int"] = PS.module.map(he.gsea_NES_intrinsic)
    extra = pd.DataFrame([dict(published_signature=n, module=m, gsea_NES=he.loc[m, "gsea_NES"], NES_int=he.loc[m, "gsea_NES_intrinsic"], gsea_p=he.loc[m, "gsea_p"], camera_p=he.loc[m, "camera_p"], signature_direction=d)
                          for n, m, d in [("DAM (brief list) incl. Spp1", "ST_DAM_brief_withSpp1", "up in DAM"), ("DAM (brief list) without Spp1", "ST_DAM_brief_noSpp1", "up in DAM"),
                                          ("MGnD incl. Spp1", "ST_MGnD_APOE_dependent", "up in MGnD"), ("Plaque-associated (no Spp1)", "ST_plaque_associated", "up near plaques"),
                                          ("Phagocytic/lysosomal", "ST_phagocytic_lysosomal", "up in phagocytic"), ("Ex vivo activation (technical)", "ST_stress_exvivo_activation", "technical"),
                                          ("Glucocorticoid stress", "ST_glucocorticoid_stress", "systemic stress"), ("BAM admixture", "ST_BAM", "admixture")]])
    D = pd.concat([PS[["published_signature", "module", "gsea_NES", "NES_int", "gsea_p", "camera_p", "signature_direction"]], extra], ignore_index=True)
    fig, ax = plt.subplots(figsize=(7.4, 6.8)); fig.subplots_adjust(left=0.47, right=0.97, top=0.92, bottom=0.15)
    dotrows(ax, [wrap(x, 60) for x in D.published_signature], D.gsea_NES.values, D.NES_int.values, D.gsea_p.values, (D.camera_p < 0.05).values)
    ax.axhline(len(D) - len(PS) - 0.5, color=GRID, lw=0.8)
    ax.text(-3.0, len(D) - len(PS) - 0.25, "sensitivity / technical", fontsize=6.3, color=TXT2)
    nes_legend(fig, y=0.035)
    fig.text(0.02, 0.008, "Marker reconstructions of published signatures (supplementary tables unreachable). Negative NES = Spp1-siRNA microglia shift away from the signature state.", fontsize=6.2, color=TXT2)
    fig.suptitle("Figure 7. Comparison with published microglial signatures", x=0.02, ha="left", fontsize=10, fontweight="bold")
    savefig(fig, "Figure7_published_signatures"); plt.close(fig)
    save_table(D, "fig7_signatures")

# =============================================================== Figure 8
def fig8():
    fig, ax = plt.subplots(figsize=(7.4, 6.8)); ax.set_xlim(0, 10); ax.set_ylim(0, 10); ax.axis("off")
    he = HE.set_index("module")
    def box(x, y, w, h, t, status):
        fc = {"rna_down": "#cfe2fb", "rna_up": "#fbd3d3", "none": "#f4f4f4", "lit": "#ffffff", "pheno": "#fff4d6"}[status]
        ax.add_patch(FancyBboxPatch((x - w / 2, y - h / 2), w, h, boxstyle="round,pad=0.02,rounding_size=0.12", fc=fc, ec=TXT2 if status != "lit" else "#9c9c9c", lw=0.9, ls="-" if status != "lit" else (0, (3, 2))))
        ax.text(x, y, t, ha="center", va="center", fontsize=6.0, color=TXT)
    def arr(a, b, solid=True, rad=0.0):
        ax.add_patch(FancyArrowPatch(a, b, arrowstyle="-|>", mutation_scale=9, color=TXT2, lw=0.9, ls="-" if solid else (0, (3, 2)), connectionstyle=f"arc3,rad={rad}"))
    nes = lambda m: f"NES {he.loc[m,'gsea_NES']:+.1f}, camera p {he.loc[m,'camera_p']:.2f}"
    box(5, 9.3, 3.2, 0.7, "Spp1 L2-siRNA (ICV, 6→8 mo)\nSpp1 mRNA −43% in CD11b⁺ (3/3 mice)", "rna_down")
    box(2.2, 7.9, 3.4, 0.75, "Less secreted OPN → αV/β1 integrins, CD44\n(receptor mRNAs unchanged; protein untested)", "lit")
    box(7.8, 7.9, 3.4, 0.75, "Less intracellular OPN → MyD88/TRAF3/p85α\n(partner mRNAs unchanged; binding untested)", "lit")
    box(5, 6.45, 5.6, 0.9, "Dampened DAM / MGnD activation programme (Spp1 removed from signatures)\n" + nes("ST_DAM_brief_noSpp1") + "; homeostatic genes and Trem2/Tyrobp/Cst7/Itgax flat", "rna_down")
    box(1.85, 4.65, 3.2, 1.05, "Lysosome / V-ATPase / CLEAR targets ↓\n" + nes("H2_V_ATPase_acidification") + "\nTREM2-ITAM proximal ↓ (fry p 0.01)", "rna_down")
    box(5, 4.65, 3.0, 1.05, "Sterol synthesis (SREBP2) ↓\nCh25h ↓ (padj 0.011), Insig1/Ldlr ↓\n" + nes("H3a_cholesterol_biosynthesis_enzymes"), "rna_down")
    box(8.3, 4.65, 3.2, 1.05, "Lipid-associated DAM arm ↓\nApoe, Gpnmb, Fabp5, Lpl, Igf1, Cd63\nER→Golgi secretion ↓ (camera p 0.004, FDR n.s.)", "rna_down")
    box(1.85, 2.55, 3.2, 0.95, "Less APOE/lipoprotein and\nsecreted DAM cargo near plaques\n(prediction: protein/lipid level)", "lit")
    box(5, 2.55, 3.0, 0.95, "Less 25-HC / altered sterol tone?\n(oxysterols not measured)", "lit")
    box(8.3, 2.55, 3.2, 0.95, "Reduced seeding / growth of\ndiffuse (APOE-rich) deposits?\nModel D (hypothesis)", "lit")
    box(5, 0.8, 6.2, 0.95, "Observed: less diffuse amyloid, compact plaques preserved\nAlternative (not excluded): less amyloid → less DAM induction (reverse causality)", "pheno")
    arr((5, 8.95), (2.7, 8.3), False); arr((5, 8.95), (7.3, 8.3), False)
    arr((2.2, 7.5), (4.0, 6.92), False); arr((7.8, 7.5), (6.0, 6.92), False)
    arr((5, 6.0), (1.9, 5.2), True); arr((5, 6.0), (5, 5.2), True); arr((5, 6.0), (8.1, 5.2), True)
    arr((1.75, 4.1), (1.75, 3.05), False); arr((5, 4.1), (5, 3.05), False); arr((8.25, 4.1), (8.25, 3.05), False)
    arr((1.75, 2.05), (3.6, 1.3), False); arr((5, 2.05), (5, 1.3), False); arr((8.25, 2.05), (6.4, 1.3), False)
    ax.plot([1.9, 0.08, 0.08], [0.8, 0.8, 6.45], color=TXT2, lw=0.9, ls=(0, (3, 2)))
    arr((0.08, 6.45), (2.18, 6.45), False)
    ax.text(-0.12, 3.6, "reverse causality?", rotation=90, fontsize=6, color=TXT2, va="center", ha="right", clip_on=False)
    h = [FancyBboxPatch((0, 0), 1, 1, fc="#cfe2fb", ec=TXT2, label="supported by this RNA-seq (lower in Spp1 siRNA)"),
         FancyBboxPatch((0, 0), 1, 1, fc="white", ec="#9c9c9c", ls=(0, (3, 2)), label="inferred from literature / untested prediction"),
         FancyBboxPatch((0, 0), 1, 1, fc="#fff4d6", ec=TXT2, label="phenotype (histology, not in this dataset)"),
         Line2D([], [], color=TXT2, lw=1, label="solid arrow: co-regulated programme in these data"), Line2D([], [], color=TXT2, lw=1, ls=(0, (3, 2)), label="dashed arrow: hypothetical causal link")]
    ax.legend(handles=h, loc="upper left", bbox_to_anchor=(-0.02, 0.0), ncol=2, fontsize=6.3)
    fig.suptitle("Figure 8. Integrated working model (best-supported: dampened lipid/lysosomal DAM arm)", x=0.02, ha="left", fontsize=10, fontweight="bold")
    fig.subplots_adjust(bottom=0.12, top=0.94)
    savefig(fig, "Figure8_integrated_model"); plt.close(fig)

if __name__ == "__main__":
    which = sys.argv[1:] or list("12345678")
    F = {"1": lambda: (fig1(), fig1s()), "2": fig2, "3": fig3, "4": fig4, "5": fig5, "6": fig6, "7": fig7, "8": fig8}
    for w in which: F[w]()

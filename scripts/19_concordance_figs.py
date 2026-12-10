#!/usr/bin/env python3
"""Phase 3c figures (+ data tables): quadrant logFC scatter by class, UpSet of significant sets, donor-level z-score heatmaps,
permutation null of the global correlation."""
import pathlib, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, seaborn as sns
ROOT = pathlib.Path(__file__).resolve().parents[1]; TAB = ROOT / "results/tables"; FIG = ROOT / "results/figures"; PB = ROOT / "data/processed/pseudobulk"
def save(fig, name):
    for e in ("pdf", "png"): fig.savefig(FIG / f"{name}.{e}", dpi=200, bbox_inches="tight")
    plt.close(fig)
d = pd.read_csv(TAB / "03_gene_classes.tsv", sep="\t").set_index("gene")
COL = {"concordant_up": "#c0392b", "concordant_down": "#2e6fb7", "BAM_specific": "#8e44ad", "microglia_specific": "#16a085",
       "discordant": "#e67e22", "interaction_other": "#d35400", "ambiguous": "#7f8c8d", "ambient_prone": "#c9b458", "unchanged": "#d9d9d9"}
# 1. quadrant scatter
fig, ax = plt.subplots(figsize=(7.5, 7))
for c in ["unchanged", "ambiguous", "ambient_prone", "interaction_other", "BAM_specific", "concordant_down", "concordant_up"]:
    s = d[d["class"] == c]
    ax.scatter(s.logFC_mg, s.logFC_bam, s=8 if c == "unchanged" else 22, c=COL[c], label=f"{c} ({len(s)})", alpha=.8 if c != "unchanged" else .5, lw=0)
lab = d[d["class"].isin(["concordant_up", "concordant_down", "BAM_specific", "interaction_other"])].assign(m=lambda x: np.minimum(x.P_mg, x.P_bam)).nsmallest(22, "m")
for g, r in lab.iterrows(): ax.annotate(g, (r.logFC_mg, r.logFC_bam), fontsize=7, xytext=(3, 3), textcoords="offset points")
ax.axhline(0, c="k", lw=.5); ax.axvline(0, c="k", lw=.5); lim = np.nanmax(np.abs(d[["logFC_mg", "logFC_bam"]].values)) * 1.05
ax.plot([-lim, lim], [-lim, lim], ls=":", c="grey", lw=.8); ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim)
g = pd.read_csv(TAB / "03_global_concordance.tsv", sep="\t").set_index("statistic") if (TAB / "03_global_concordance.tsv").exists() else None
ttl = "AD vs NCI log2FC, both regions (donor-blocked)"
if g is not None: ttl += f"\nSpearman {g.loc['spearman_lfc','observed']:.2f}; permutation null mean {g.loc['spearman_lfc','null_mean']:.2f}, p = {g.loc['spearman_lfc','perm_p_one_sided']:.3f}"
ax.set(xlabel="Microglia log2FC (AD vs NCI)", ylabel="BAM log2FC (AD vs NCI)", title=ttl); ax.legend(fontsize=7, loc="upper left", frameon=False)
save(fig, "03_quadrant_scatter")
d[["logFC_mg", "logFC_bam", "FDR_mg", "FDR_bam", "FDR_int", "class"]].to_csv(TAB / "03_quadrant_scatter_data.tsv", sep="\t")
# 2. UpSet of significant sets (FDR<0.1), ambient-prone excluded
x = d[~d.ambient_prone]
ind = pd.DataFrame({"MG up": (x.FDR_mg < .1) & (x.logFC_mg > 0), "MG down": (x.FDR_mg < .1) & (x.logFC_mg < 0),
    "BAM up": (x.FDR_bam < .1) & (x.logFC_bam > 0), "BAM down": (x.FDR_bam < .1) & (x.logFC_bam < 0), "Interaction": x.FDR_int < .1})
ind = ind[ind.any(axis=1)]; ind.to_csv(TAB / "03_upset_data.tsv", sep="\t")
# minimal UpSet (upsetplot is incompatible with the installed pandas/matplotlib)
combo = ind.apply(lambda r: tuple(r.values), axis=1).value_counts()
fig, (a1, a2) = plt.subplots(2, 1, figsize=(max(5, .55 * len(combo) + 2), 5), gridspec_kw={"height_ratios": [2.2, 1.3]}, sharex=True)
x = np.arange(len(combo)); a1.bar(x, combo.values, color="#444"); a1.set_ylabel("genes")
for i, v in enumerate(combo.values): a1.text(i, v, str(v), ha="center", va="bottom", fontsize=8)
for j, name in enumerate(ind.columns):
    for i, k in enumerate(combo.index):
        a2.scatter(i, j, s=55, c="#222" if k[j] else "#ddd", zorder=3)
    on = [i for i, k in enumerate(combo.index) if k[j]]
for i, k in enumerate(combo.index):
    ys = [j for j in range(len(k)) if k[j]]
    if len(ys) > 1: a2.plot([i, i], [min(ys), max(ys)], c="#222", lw=2, zorder=2)
a2.set_yticks(range(len(ind.columns))); a2.set_yticklabels(ind.columns); a2.set_xticks([]); a2.set_ylim(-.5, len(ind.columns) - .5)
a1.set_title("Significant (FDR<0.1) sets, both-region models, ambient-prone genes excluded"); a1.spines[["top", "right"]].set_visible(False)
combo.rename(lambda k: " & ".join(n for n, f in zip(ind.columns, k) if f)).to_csv(TAB / "03_upset_counts.tsv", sep="\t", header=["n"])
save(fig, "03_upset")
# 3. donor-level heatmaps (logCPM z-score per gene within cell type), top genes per class
pb = pd.read_csv(PB / "pb_decontX.tsv.gz", sep="\t", index_col=0); cd = pd.read_csv(PB / "pb_coldata.tsv", sep="\t")
cd = cd[cd.n_nuclei >= 10].sort_values(["celltype", "region", "diagnosis", "donor"]); cpm = np.log2(pb[cd["sample"]] / pb[cd["sample"]].sum() * 1e6 + 1)
classes = ["concordant_up", "concordant_down", "BAM_specific", "interaction_other"]
genes = []
for c in classes: genes += list(d[d["class"] == c].assign(m=lambda x: np.minimum(x.P_mg, x.P_bam)).nsmallest(12, "m").index)
Z = []
for ct in ["microglia", "BAM"]:
    s = cd[cd.celltype == ct]["sample"]; m = cpm.loc[genes, s]; Z.append(m.sub(m.mean(1), axis=0).div(m.std(1) + 1e-9, axis=0))
Z = pd.concat(Z, axis=1); Z.to_csv(TAB / "03_heatmap_zscores.tsv", sep="\t")
cols = cd.set_index("sample").loc[Z.columns]
colc = pd.DataFrame({"cell type": cols.celltype.map({"microglia": "#1b9e77", "BAM": "#7570b3"}),
                     "diagnosis": cols.diagnosis.map({"AD": "#d95f02", "NCI": "#666666"}),
                     "region": cols.region.map({"Hippocampus": "#e6ab02", "Superior frontal cortex": "#a6761d"})}, index=Z.columns)
rowc = pd.Series([COL[d.loc[g, "class"]] for g in genes], index=genes, name="class")
cg = sns.clustermap(Z.clip(-2.5, 2.5), row_cluster=False, col_cluster=False, cmap="RdBu_r", center=0, col_colors=colc, row_colors=rowc,
                    xticklabels=False, yticklabels=True, figsize=(11, 12), cbar_kws={"label": "z (log2 CPM, within cell type)"})
cg.ax_heatmap.set_xlabel("donor × region pseudobulk (microglia | BAM; ordered by region, diagnosis)")
save(cg.fig, "03_heatmap_top_genes")
# 4. permutation null
f = TAB / "03_global_concordance_null_draws.tsv.gz"
if f.exists() and g is not None:
    nd = pd.read_csv(f, sep="\t")
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.5))
    for a, k in zip(ax, ["spearman_lfc", "spearman_t", "weighted_pearson_lfc"]):
        a.hist(nd[k], bins=40, color="#bbbbbb"); a.axvline(g.loc[k, "observed"], c="#c0392b", lw=2)
        a.set(title=f"{k}\nobs {g.loc[k,'observed']:.2f}, null {g.loc[k,'null_mean']:.2f}±{g.loc[k,'null_sd']:.2f}, p={g.loc[k,'perm_p_one_sided']:.3f}", xlabel="correlation (diagnosis permuted across donors)")
    save(fig, "03_global_concordance_null")
print("ok")

"""Phase 8 prep: donor-level plots for divergent genes (BAM_specific + interaction_other classes, and nominal interaction genes from the axis review).
Values: logCPM of decontX pseudobulk per donor x region x cell type (>= 10 nuclei). Output results/figures/08_divergent_donor_genes.{pdf,png}
and results/tables/08_divergent_donor_genes.tsv. Stats in titles from DE_interaction_bothregions.tsv (interaction log2FC, FDR)."""
import pathlib, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
root = pathlib.Path(__file__).resolve().parents[1]; tab = root / "results/tables"; fig = root / "results/figures"
cls = pd.read_csv(tab / "03_gene_classes.tsv", sep="\t").set_index("gene")
genes = list(cls.index[cls["class"].isin(["BAM_specific", "interaction_other"])]) + ["ABCA1", "CSF1R", "PPARG", "LIPA"]
it = pd.read_csv(tab / "DE_interaction_bothregions.tsv", sep="\t").drop_duplicates("gene").set_index("gene")
pb = pd.read_csv(root / "data/processed/pseudobulk/pb_decontX.tsv.gz", sep="\t", index_col=0)
cd = pd.read_csv(root / "data/processed/pseudobulk/pb_coldata.tsv", sep="\t").set_index("sample"); cd = cd[cd.n_nuclei >= 10]
lc = np.log2(pb[cd.index] / pb[cd.index].sum() * 1e6 + 1)
L = lc.loc[[g for g in genes if g in lc.index]].T.join(cd[["donor", "celltype", "region", "diagnosis"]])
L.to_csv(tab / "08_divergent_donor_genes.tsv", sep="\t")
n = len(genes); f, axs = plt.subplots(2, int(np.ceil(n / 2)), figsize=(2.6 * int(np.ceil(n / 2)), 6.5))
for ax, g in zip(axs.flat, genes):
    for i, (ct, dx) in enumerate([("microglia", "NCI"), ("microglia", "AD"), ("BAM", "NCI"), ("BAM", "AD")]):
        v = L[(L.celltype == ct) & (L.diagnosis == dx)]
        x = i + np.random.default_rng(i).uniform(-.15, .15, len(v))
        ax.scatter(x, v[g], s=14, c=np.where(v.region == "Hippocampus", "#2c7fb8" if dx == "NCI" else "#c0392b", "#9ecae1" if dx == "NCI" else "#f4a582"), edgecolor="k", lw=.3)
        ax.plot([i - .25, i + .25], [v[g].median()] * 2, c="k", lw=1.5)
    ax.set_xticks(range(4), ["MG\nNCI", "MG\nAD", "BAM\nNCI", "BAM\nAD"], fontsize=7)
    r = it.loc[g] if g in it.index else None
    ax.set_title(f"{g}\nint. log2FC {r.logFC:+.2f}, FDR {r.FDR:.2f}" if r is not None else f"{g}\n(not in interaction universe)", fontsize=8)
    ax.set_ylabel("logCPM", fontsize=7)
for ax in axs.flat[n:]: ax.axis("off")
f.suptitle("Divergent genes, donor-level pseudobulk (dark = hippocampus, light = cortex; bar = median)", fontsize=10); f.tight_layout()
for e in ["pdf", "png"]: f.savefig(fig / f"08_divergent_donor_genes.{e}", dpi=200)
print("ok", genes)

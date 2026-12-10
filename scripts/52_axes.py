"""Phase 8 prep: evaluate the README's candidate disease axes against the data.
Gene sets: MSigDB terms already tested in 22_gsea.R (padj = BH within model x collection, from gsea_all.tsv). Marker genes: both-region DE tables.
Outputs results/tables/08_axes_genesets.tsv, 08_axes_genes.tsv; figure 08_axes (gene-set NES panel + gene logFC panel)."""
import pathlib, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
root = pathlib.Path(__file__).resolve().parents[1]; tab = root / "results/tables"; fig = root / "results/figures"
AX = {"clearance/ECM/phagocytosis": (["REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION", "GOBP_PHAGOCYTOSIS", "GOBP_ENDOCYTOSIS", "GOBP_RECEPTOR_MEDIATED_ENDOCYTOSIS"],
                                     ["LYVE1", "MRC1", "CD163", "F13A1", "STAB1", "SIGLEC1", "MSR1", "COLEC12", "MERTK"]),
      "BBB/antigen presentation/chemokines": (["REACTOME_MHC_CLASS_II_ANTIGEN_PRESENTATION", "GOBP_ANTIGEN_PROCESSING_AND_PRESENTATION", "GOBP_RESPONSE_TO_CHEMOKINE", "GOBP_LEUKOCYTE_CELL_CELL_ADHESION"],
                                              ["HLA-DRA", "HLA-DRB1", "CD74", "CCL3", "CCL4", "CXCL8", "ICAM1", "ITGAL", "ITGB2"]),
      "lipid/APOE/lysosome": (["GOBP_CHOLESTEROL_EFFLUX", "GOBP_INTRACELLULAR_LIPID_TRANSPORT", "GOBP_ENDOSOME_TO_LYSOSOME_TRANSPORT"],
                              ["APOE", "APOC1", "TREM2", "TYROBP", "ABCA1", "ABCG1", "LPL", "PPARG", "LIPA", "CTSB", "CTSD", "GPNMB", "SPP1"]),
      "complement/synapse": (["HALLMARK_COMPLEMENT", "WP_COMPLEMENT_SYSTEM"], ["C1QA", "C1QB", "C1QC", "C3", "CR1", "ITGAM", "CSF1R", "P2RY12", "CX3CR1"]),
      "iron/heme scavenging": (["HALLMARK_HEME_METABOLISM", "GOBP_INTRACELLULAR_IRON_ION_HOMEOSTASIS"], ["CD163", "HMOX1", "FTL", "FTH1", "SLC40A1", "TFRC", "HBB"])}
g = pd.read_csv(tab / "gsea/gsea_all.tsv", sep="\t")
M = ["microglia_bothregions", "BAM_bothregions", "interaction_bothregions"]
gs = []
for ax, (sets, _) in AX.items():
    for s in sets:
        for m in M:
            r = g[(g.pathway == s) & (g.model == m)]
            gs.append(dict(axis=ax, set=s, model=m, size=r["size"].iloc[0] if len(r) else np.nan, NES=r.NES.iloc[0] if len(r) else np.nan, padj=r.padj.iloc[0] if len(r) else np.nan))
GS = pd.DataFrame(gs); GS.to_csv(tab / "08_axes_genesets.tsv", sep="\t", index=False)
DE = {k: pd.read_csv(tab / f"DE_{k}_bothregions.tsv", sep="\t").drop_duplicates("gene").set_index("gene") for k in ["microglia", "BAM", "interaction"]}
ge = []
for ax, (_, genes) in AX.items():
    for x in genes:
        row = dict(axis=ax, gene=x)
        for k, d in DE.items():
            row[f"logFC_{k}"] = d.logFC.get(x, np.nan); row[f"P_{k}"] = d.P.get(x, np.nan); row[f"FDR_{k}"] = d.FDR.get(x, np.nan)
        ge.append(row)
GE = pd.DataFrame(ge); GE.to_csv(tab / "08_axes_genes.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); print(GS.pivot_table(index=["axis", "set"], columns="model", values="NES").round(2).to_string())
print(GS[GS.padj < 0.1].round(3).to_string())
print(GE.round(3).to_string())
f, axs = plt.subplots(1, 2, figsize=(14, 9), gridspec_kw=dict(width_ratios=[1, 1.1]))
P = GS.pivot_table(index="set", columns="model", values="NES", dropna=False).reindex(columns=M); Q = GS.pivot_table(index="set", columns="model", values="padj", dropna=False).reindex(index=P.index, columns=M)
order = [s for ax in AX for s in AX[ax][0]]; P = P.reindex(order); Q = Q.reindex(order)
im = axs[0].imshow(P.values, cmap="RdBu_r", vmin=-2.5, vmax=2.5, aspect="auto")
for i in range(P.shape[0]):
    for j in range(P.shape[1]):
        axs[0].text(j, i, "n/t" if np.isnan(P.values[i, j]) else ("*" if Q.values[i, j] < 0.1 else ""), ha="center", va="center", fontsize=7 if np.isnan(P.values[i, j]) else 11, color="grey" if np.isnan(P.values[i, j]) else "k")
axs[0].set_yticks(range(len(order)), [s[:45] for s in order], fontsize=7); axs[0].set_xticks(range(3), ["microglia", "BAM", "interaction"], fontsize=8)
plt.colorbar(im, ax=axs[0], shrink=.4, label="NES"); axs[0].set_title("Axis gene sets (GSEA, both regions; * FDR<0.1; n/t not testable)", fontsize=9)
L = GE.set_index("gene")[["logFC_microglia", "logFC_BAM", "logFC_interaction"]]; L = L[~L.index.duplicated()]
Pg = GE.set_index("gene")[["P_microglia", "P_BAM", "P_interaction"]]; Pg = Pg[~Pg.index.duplicated()]
im2 = axs[1].imshow(L.values, cmap="RdBu_r", vmin=-2, vmax=2, aspect="auto")
for i in range(L.shape[0]):
    for j in range(3):
        v = L.values[i, j]; axs[1].text(j, i, "n/t" if np.isnan(v) else ("*" if Pg.values[i, j] < 0.05 else ""), ha="center", va="center", fontsize=6 if np.isnan(v) else 10, color="grey" if np.isnan(v) else "k")
axs[1].set_yticks(range(len(L)), L.index, fontsize=7); axs[1].set_xticks(range(3), ["microglia", "BAM", "interaction"], fontsize=8)
plt.colorbar(im2, ax=axs[1], shrink=.4, label="log2FC (AD vs NCI)"); axs[1].set_title("Axis marker genes (* nominal P<0.05; n/t = below expression filter)", fontsize=9)
f.tight_layout()
for e in ["pdf", "png"]: f.savefig(fig / f"08_axes.{e}", dpi=200)

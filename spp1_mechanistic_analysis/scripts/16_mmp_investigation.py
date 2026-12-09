"""Thorough MMP / TIMP investigation in both sorted fractions, with a dedicated Mmp9 deep dive.
Checks: detection and expression level, whether the gene was testable at all, DE statistics,
carry-over and neutrophil-contamination confounding, and detection power at n=3v3."""
import os, sys, itertools
import numpy as np, pandas as pd
from scipy import stats
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":8,"axes.titlesize":9,"axes.spines.top":False,
                     "axes.spines.right":False,"axes.edgecolor":"#666666","axes.linewidth":0.6,
                     "legend.frameon":False,"pdf.fonttype":42})
NTC_C, SPP_C, TXT = "#257de0", "#f47230", "#191919"

ann, cnt, cpm = load_matrix()
de1 = pd.read_csv(P("results/differential_expression/complete_differential_expression.tsv"), sep="\t", low_memory=False)
de2 = pd.read_csv(P("results/differential_expression/complete_differential_expression_ACSA2.tsv"), sep="\t", low_memory=False)
cov = pd.read_csv(P("results/differential_expression/design_covariates_CD11b.tsv"), sep="\t").set_index("sample")
sets = load_sets()

fam = ann[ann.gene_name.str.match(r"^(Mmp\d|Timp\d)", na=False)].copy()
fam = fam[~fam.gene_name.str.contains("os1|Rik", na=False)]
d1 = de1.set_index("gene_id"); d2 = de2.set_index("gene_id")

# neutrophil contamination score per CD11b sample (frozen CT_neutrophil panel)
neut_ids = [g for g in sets["CT_neutrophil"] if g in cpm.index]
neut = np.log2(cpm.loc[neut_ids, CD11B].sum() + 1)
carry = cov.loc[CD11B, "carryover"]

rows = []
for gid, r in fam.iterrows():
    g = r.gene_name
    mg_cpm, ac_cpm = cpm.loc[gid, CD11B], cpm.loc[gid, ACSA2]
    mg_cnt = cnt.loc[gid, CD11B]
    rec = dict(gene=g, CD11b_mean_CPM=round(mg_cpm.mean(), 2), ACSA2_mean_CPM=round(ac_cpm.mean(), 2),
               CD11b_min_count=round(mg_cnt.min(), 1), CD11b_max_count=round(mg_cnt.max(), 1),
               n_samples_count_ge10=int((mg_cnt >= 10).sum()),
               tested_CD11b=gid in d1.index, tested_ACSA2=gid in d2.index)
    if gid in d1.index:
        x = d1.loc[gid]
        rec.update(CD11b_log2FC=round(x.log2FC, 3), CD11b_p=round(x.pvalue, 4),
                   CD11b_padj=round(x.padj, 3) if pd.notna(x.padj) else np.nan,
                   CD11b_intrinsic=x.microglia_intrinsic)
    if gid in d2.index:
        y = d2.loc[gid]
        rec.update(ACSA2_log2FC=round(y.log2FC, 3), ACSA2_p=round(y.pvalue, 4))
    if mg_cpm.mean() > 0:
        rec["r_neutrophil"] = round(np.corrcoef(np.log2(mg_cpm.values + 1), neut.values)[0, 1], 2)
        rec["r_carryover"] = round(np.corrcoef(np.log2(mg_cpm.values + 1), carry.values)[0, 1], 2)
    rows.append(rec)
T = pd.DataFrame(rows).sort_values("CD11b_mean_CPM", ascending=False)
T.to_csv(P("results/mmp_timp_full_table.tsv"), sep="\t", index=False)
pd.set_option("display.width", 250)
print("=== All MMP / TIMP genes, both fractions (sorted by microglial expression)")
print(T[["gene","CD11b_mean_CPM","ACSA2_mean_CPM","n_samples_count_ge10","tested_CD11b",
         "CD11b_log2FC","CD11b_p","CD11b_padj","CD11b_intrinsic","r_neutrophil","r_carryover"]].to_string(index=False))

# ---------------- Mmp9 deep dive
gid9 = ann.index[ann.gene_name == "Mmp9"][0]
print("\n=== Mmp9 deep dive")
print("raw counts  CD11b:", dict(zip(CD11B, cnt.loc[gid9, CD11B].round(1))))
print("CPM         CD11b:", dict(zip(CD11B, cpm.loc[gid9, CD11B].round(2))))
print("raw counts  ACSA2:", dict(zip(ACSA2, cnt.loc[gid9, ACSA2].round(1))))
print("tested in CD11b DE table:", gid9 in d1.index, "| tested in ACSA2:", gid9 in d2.index)
print("neutrophil panel CPM per CD11b sample:", dict(zip(CD11B, cpm.loc[neut_ids, CD11B].sum().round(0))))
m9 = cpm.loc[gid9, CD11B].values
print(f"Mmp9 vs neutrophil score: r = {np.corrcoef(np.log2(m9+1), neut.values)[0,1]:.2f}")
for partner in ["S100a8","S100a9","Retnlg","Ngp","Camp","Lcn2","Ltf"]:
    ix = ann.index[ann.gene_name == partner]
    if len(ix):
        v = cpm.loc[ix[0], CD11B]
        print(f"   {partner:8s} CPM {np.round(v.values,1)}  r(Mmp9) = {np.corrcoef(np.log2(m9+1), np.log2(v.values+1))[0,1]:.2f}")

# detection power: what fold change would have been detectable for a gene at Mmp9's depth?
tested = de1[de1.stat.notna()]
band = tested[(tested.baseMean > 0.5) & (tested.baseMean < 20)]
print(f"\nGenes with baseMean 0.5-20 that reached padj<0.05: {int((band.padj<0.05).sum())} of {len(band)}")
print(f"median |log2FC| among tested genes in that band: {band.log2FC.abs().median():.2f};  "
      f"smallest |log2FC| reaching padj<0.05 in that band: "
      f"{band.loc[band.padj<0.05,'log2FC'].abs().min() if (band.padj<0.05).any() else float('nan')}")

# ---------------- figure
show = T[T.CD11b_mean_CPM >= 1].gene.tolist()
fig, axs = plt.subplots(1, 2, figsize=(11, 4.6), gridspec_kw=dict(width_ratios=[1.45, 1]))
ax = axs[0]; y = np.arange(len(show))[::-1]
for i, g in zip(y, show):
    gid = ann.index[ann.gene_name == g][0]
    ax.scatter(np.log10(cpm.loc[gid, CD11B[:3]] + .01), [i]*3, s=26, color=NTC_C, edgecolor="white", linewidth=.7, zorder=3)
    ax.scatter(np.log10(cpm.loc[gid, CD11B[3:]] + .01), [i]*3, s=26, color=SPP_C, edgecolor="white", linewidth=.7, zorder=3)
ax.set_yticks(y); ax.set_yticklabels(show, fontsize=7)
ax.axvline(np.log10(1.01), color="#dddddd", lw=.8, ls=(0,(4,3)), zorder=0)
ax.set_xlabel("log10 CPM (per sample)"); ax.set_title("MMP/TIMP expression in CD11b+ microglia", loc="left")
ax.legend(handles=[plt.Line2D([],[],marker="o",ls="",color=NTC_C,label="NTC"),
                   plt.Line2D([],[],marker="o",ls="",color=SPP_C,label="Spp1 siRNA")], fontsize=7, loc="lower right")
ax = axs[1]
ax.scatter(neut.values[:3], np.log2(m9[:3]+1), s=70, color=NTC_C, edgecolor="white", linewidth=1.1, zorder=3, label="NTC")
ax.scatter(neut.values[3:], np.log2(m9[3:]+1), s=70, color=SPP_C, edgecolor="white", linewidth=1.1, zorder=3, label="Spp1 siRNA")
for i, s in enumerate(CD11B):
    ax.annotate(s.replace("55ZS67_","m"), (neut.values[i], np.log2(m9[i]+1)), fontsize=6.5, color=TXT,
                xytext=(5,3), textcoords="offset points")
ax.set_xlabel("neutrophil marker panel, log2 CPM"); ax.set_ylabel("Mmp9, log2 CPM")
ax.set_title(f"Mmp9 tracks neutrophil carry-over (r = {np.corrcoef(np.log2(m9+1), neut.values)[0,1]:.2f})", loc="left")
ax.legend(fontsize=7)
fig.suptitle("MMP family and Mmp9 contamination check", x=0.01, ha="left", fontsize=10.5, fontweight="bold")
fig.tight_layout()
for e in ("pdf","png"): fig.savefig(P(f"figures/skeptic/mmp_investigation.{e}"), dpi=200, bbox_inches="tight")
print("\nfigure: figures/skeptic/mmp_investigation.png")

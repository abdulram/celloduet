"""Standard bulk RNA-seq checks on the claimed pathways, in BOTH sorted fractions.
CD11b+ = microglia (where the claim lives); ACSA-2+ = same mice, different cells = control contrast.
Outputs: protein-coding volcanoes, per-sample gene plots, sign test, exact sample-label permutation."""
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
NTC_C, SPP_C, GRAY, TXT = "#257de0", "#f47230", "#9c9c9c", "#191919"
ann, cnt, cpm = load_matrix()
sets = load_sets()

F = {}
d1 = pd.read_csv(P("results/differential_expression/complete_differential_expression.tsv"), sep="\t", low_memory=False)
d1 = d1[d1.stat.notna()]
v1 = pd.read_csv(P("results/differential_expression/vst_CD11b.tsv"), sep="\t", index_col=0); v1.columns=[c.lstrip("X") for c in v1.columns]
F["CD11b+ (microglia)"] = dict(de=d1, vst=v1, samples=CD11B)
d2 = pd.read_csv(P("results/differential_expression/complete_differential_expression_ACSA2.tsv"), sep="\t", low_memory=False)
d2 = d2[d2.stat.notna()]
v2 = pd.read_csv(P("results/differential_expression/vst_ACSA2.tsv"), sep="\t", index_col=0); v2.columns=[c.lstrip("X") for c in v2.columns]
F["ACSA-2+ (astro/oligo)"] = dict(de=d2, vst=v2, samples=ACSA2)

# ---------------- volcanoes, protein-coding only
LAB = ["Spp1","Ch25h","Fabp5","Gpnmb","Apoe","Igf1","Cd63","Hmgcr","Insig1","Ldlr","Cyp51","Sqle","Ctsb","Lamp1",
       "Atp6v0d1","Trem2","Cst7","P2ry12","Gpr37l1","Slc1a2","Plp1","Mrc2","Lat2","Chst1","Mcoln3","Fkbp5","Ddit4","Klf9"]
fig, axs = plt.subplots(1, 2, figsize=(10.2, 5.2))
for ax, (fname, D) in zip(axs, F.items()):
    pc = D["de"][D["de"].gene_biotype == "protein_coding"]
    sig = pc.padj < 0.05
    ax.scatter(pc.log2FC[~sig], -np.log10(pc.pvalue[~sig]), s=4, color="#d4d4d4", linewidth=0, rasterized=True)
    ax.scatter(pc.log2FC[sig], -np.log10(pc.pvalue[sig]), s=18, color="#ec4647", linewidth=0,
               label=f"padj < 0.05 (n={int(sig.sum())})")
    for g in LAB:
        r = pc[pc.gene_name == g]
        if not len(r): continue
        r = r.iloc[0]
        col = TXT if (r.padj < 0.05) else "#808080"
        ax.scatter([r.log2FC], [-np.log10(r.pvalue)], s=20, facecolor="none", edgecolor=col, linewidth=0.9, zorder=3)
        ax.annotate(g, (r.log2FC, -np.log10(r.pvalue)), fontsize=6.3, color=col, xytext=(4,3),
                    textcoords="offset points", arrowprops=dict(arrowstyle="-", color="#c4c4c4", lw=0.4))
    if sig.any():
        fl = -np.log10(pc.pvalue[sig].max())
        ax.axhline(fl, color=GRAY, lw=0.7, ls=(0,(4,3)))
        ax.annotate("FDR 0.05", (0.01, fl), xycoords=("axes fraction","data"), fontsize=6.3,
                    color="#666666", va="bottom")
    ax.axvline(0, color="#ececec", lw=0.8, zorder=0)
    ax.set_xlabel("log2 fold change (Spp1 siRNA / NTC)"); ax.set_ylabel("−log10 p")
    ax.set_title(f"{fname} — {len(pc)} protein-coding genes tested", loc="left")
    ax.legend(loc="upper left", fontsize=7)
fig.suptitle("Volcano plots, protein-coding genes only, same mice", x=0.01, ha="left", fontsize=11, fontweight="bold")
fig.tight_layout()
for e in ("pdf","png"): fig.savefig(P(f"figures/skeptic/volcano_protein_coding_both_fractions.{e}"), dpi=200, bbox_inches="tight")
plt.close(fig)

# ---------------- standard pathway checks in both fractions
KEY = {"H3a_cholesterol_biosynthesis_enzymes":"Cholesterol biosynthesis",
       "TF_SREBF2_targets":"SREBP2 targets",
       "H2_lysosomal_proteolysis":"Lysosomal proteases",
       "H2_V_ATPase_acidification":"V-ATPase",
       "H2_TFEB_TFE3_CLEAR_targets":"TFEB/CLEAR targets",
       "ST_DAM_brief_noSpp1":"DAM, Spp1 removed",
       "H7_lipoprotein_secretion_APOE":"APOE/lipoprotein",
       "H6_oxysterol_enzymes":"Oxysterol enzymes",
       "ST_homeostatic_brief":"CTRL homeostatic",
       "H6_ISG_footprint":"CTRL interferon",
       "H5_inflammasome_assembly_pyroptosis":"CTRL inflammasome",
       "ST_glucocorticoid_stress":"CTRL glucocorticoid",
       "H9_proteasome_constitutive":"CTRL proteasome"}
splits = [list(c) for c in itertools.combinations(range(6), 3) if 0 in c]  # 10 unique partitions
def check(D, ids):
    de, vst, S = D["de"], D["vst"], D["samples"]
    ids = [g for g in ids if g in set(de.gene_id)]
    if len(ids) < 3: return None
    sub = de[de.gene_id.isin(ids)]
    n, ndown = len(sub), int((sub.log2FC < 0).sum())
    binom = min(1.0, stats.binomtest(max(ndown, n-ndown), n, 0.5, alternative="greater").pvalue * 2)
    z = vst.loc[[i for i in ids if i in vst.index], S]
    z = z.sub(z.mean(axis=1), axis=0).div(z.std(axis=1).replace(0, np.nan), axis=0).dropna()
    sc = z.mean(axis=0).values
    diffs = [abs(sc[s].mean() - sc[[i for i in range(6) if i not in s]].mean()) for s in splits]
    obs = abs(sc[3:].mean() - sc[:3].mean())
    rank = int(sum(np.array(diffs) >= obs - 1e-12))
    return dict(n=n, pct_down=round(100*ndown/n), mean_log2FC=round(sub.log2FC.mean(),3),
                n_padj05=int((sub.padj < 0.05).sum()), sign_p=round(binom,4), perm_p=round(rank/len(splits),2))
rows = []
for m, nice in KEY.items():
    r = {"pathway": nice}
    for fname, D in F.items():
        c = check(D, sets[m])
        tag = "mg" if "CD11b" in fname else "ac"
        if c: r.update({f"{tag}_{k}": v for k, v in c.items()})
    rows.append(r)
T = pd.DataFrame(rows)
T.to_csv(P("results/skeptic_standard_checks_both_fractions.tsv"), sep="\t", index=False)
pd.set_option("display.width", 250)
print(T[["pathway","mg_n","mg_pct_down","mg_mean_log2FC","mg_sign_p","mg_perm_p",
         "ac_n","ac_pct_down","ac_mean_log2FC","ac_sign_p","ac_perm_p"]].to_string(index=False))

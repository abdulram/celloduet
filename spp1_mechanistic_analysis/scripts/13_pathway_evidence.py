"""Properly calibrated competitive tests + per-sample views, both fractions.
Sign test is against the genome-wide background proportion (not 0.5).
Wilcoxon compares module gene t-statistics to all other tested genes.
camera (already computed for CD11b) is the conservative standard that accounts for inter-gene correlation."""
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
sets = load_sets(); ann, cnt, cpm = load_matrix()
F = {}
for nm, de_f, vst_f, S in [("CD11b+ microglia","complete_differential_expression.tsv","vst_CD11b.tsv",CD11B),
                           ("ACSA-2+ astro/oligo","complete_differential_expression_ACSA2.tsv","vst_ACSA2.tsv",ACSA2)]:
    d = pd.read_csv(P("results/differential_expression", de_f), sep="\t", low_memory=False); d = d[d.stat.notna()]
    v = pd.read_csv(P("results/differential_expression", vst_f), sep="\t", index_col=0); v.columns=[c.lstrip("X") for c in v.columns]
    F[nm] = dict(de=d, vst=v, S=S, bg_down=(d.log2FC<0).mean())
cam = pd.read_csv(P("results/hypothesis_enrichment/camera_fry_roast_hypothesis_modules.tsv"), sep="\t")
cam = cam[cam.universe=="all"].set_index("module")
splits = [list(c) for c in itertools.combinations(range(6),3) if 0 in c]
KEY = {"H3a_cholesterol_biosynthesis_enzymes":"Cholesterol biosynthesis","TF_SREBF2_targets":"SREBP2 targets",
       "H2_lysosomal_proteolysis":"Lysosomal proteases","H2_V_ATPase_acidification":"V-ATPase",
       "H2_TFEB_TFE3_CLEAR_targets":"TFEB/CLEAR targets","ST_DAM_brief_noSpp1":"DAM, Spp1 removed",
       "H7_lipoprotein_secretion_APOE":"APOE/lipoprotein","H6_oxysterol_enzymes":"Oxysterol enzymes",
       "ST_homeostatic_brief":"CTRL homeostatic","H6_ISG_footprint":"CTRL interferon",
       "H5_inflammasome_assembly_pyroptosis":"CTRL inflammasome","ST_glucocorticoid_stress":"CTRL glucocorticoid"}
rows=[]
for m,nice in KEY.items():
    r={"pathway":nice}
    for tag,(fn,D) in zip(["mg","ac"], F.items()):
        de=D["de"]; ids=[g for g in sets[m] if g in set(de.gene_id)]
        if len(ids)<3: continue
        sub=de[de.gene_id.isin(ids)]; oth=de[~de.gene_id.isin(ids)]
        n=len(sub); ndown=int((sub.log2FC<0).sum())
        bg=D["bg_down"]
        # two-sided binomial against the genome-wide background proportion
        bp=stats.binomtest(ndown,n,bg).pvalue
        w=stats.mannwhitneyu(sub.stat, oth.stat, alternative="two-sided").pvalue
        z=D["vst"].loc[[i for i in ids if i in D["vst"].index], D["S"]]
        z=z.sub(z.mean(axis=1),axis=0).div(z.std(axis=1).replace(0,np.nan),axis=0).dropna()
        sc=z.mean(axis=0).values
        diffs=[abs(sc[s].mean()-sc[[i for i in range(6) if i not in s]].mean()) for s in splits]
        obs=abs(sc[3:].mean()-sc[:3].mean())
        r.update({f"{tag}_n":n, f"{tag}_pct_down":round(100*ndown/n), f"{tag}_signP_vs_bg":f"{bp:.1e}",
                  f"{tag}_wilcoxP":f"{w:.1e}", f"{tag}_permP":round(sum(np.array(diffs)>=obs-1e-12)/10,2)})
    r["mg_cameraP"]=round(cam.loc[m,"camera_p"],3) if m in cam.index else np.nan
    r["mg_cameraFDR"]=round(cam.loc[m,"camera_FDR_family"],3) if m in cam.index else np.nan
    rows.append(r)
T=pd.DataFrame(rows); T.to_csv(P("results/pathway_evidence_both_fractions.tsv"),sep="\t",index=False)
pd.set_option("display.width",260)
print(f'background pct-down:  CD11b {100*F["CD11b+ microglia"]["bg_down"]:.1f}%   ACSA2 {100*F["ACSA-2+ astro/oligo"]["bg_down"]:.1f}%\n')
print(T[["pathway","mg_n","mg_pct_down","mg_signP_vs_bg","mg_wilcoxP","mg_permP","mg_cameraP","mg_cameraFDR",
         "ac_pct_down","ac_signP_vs_bg","ac_wilcoxP","ac_permP"]].to_string(index=False))

# ---------------- figure: per-sample module scores + per-gene log2FC, both fractions
SHOW=["H3a_cholesterol_biosynthesis_enzymes","H2_V_ATPase_acidification","ST_DAM_brief_noSpp1","ST_glucocorticoid_stress"]
fig,axs=plt.subplots(2,4,figsize=(11.6,6.2))
for row,(fn,D) in enumerate(F.items()):
    for col,m in enumerate(SHOW):
        ax=axs[row,col]; ids=[g for g in sets[m] if g in D["vst"].index]
        z=D["vst"].loc[ids,D["S"]]; z=z.sub(z.mean(axis=1),axis=0).div(z.std(axis=1).replace(0,np.nan),axis=0).dropna()
        sc=z.mean(axis=0).values
        for i,(g,c) in enumerate([("NTC",NTC_C),("Spp1",SPP_C)]):
            v=sc[:3] if i==0 else sc[3:]
            ax.scatter(np.full(3,i)+np.array([-.09,0,.09]),v,s=42,color=c,edgecolor="white",linewidth=1.1,zorder=3)
            ax.hlines(v.mean(),i-.26,i+.26,color=TXT,lw=1.2)
        ax.set_xticks([0,1]); ax.set_xticklabels(["NTC","Spp1\nsiRNA"],fontsize=7); ax.set_xlim(-.55,1.55)
        ax.axhline(0,color="#ececec",lw=.8,zorder=0)
        if col==0: ax.set_ylabel(f"{fn.split()[0]}\nmodule score (mean z)",fontsize=7.5)
        ax.set_title(KEY[m].replace("CTRL ","control: "),loc="left",fontsize=8)
fig.suptitle("Per-sample module scores — every mouse shown. Top: microglia. Bottom: astro/oligo from the SAME mice.",
             x=0.01,ha="left",fontsize=10,fontweight="bold")
fig.tight_layout()
for e in ("pdf","png"): fig.savefig(P(f"figures/skeptic/module_scores_per_sample_both_fractions.{e}"),dpi=200,bbox_inches="tight")
plt.close(fig)

# per-gene log2FC, cholesterol pathway, both fractions
ids=sets["H3a_cholesterol_biosynthesis_enzymes"]
g1=F["CD11b+ microglia"]["de"].set_index("gene_id"); g2=F["ACSA-2+ astro/oligo"]["de"].set_index("gene_id")
common=[i for i in ids if i in g1.index and i in g2.index]
nmz=[ann.loc[i,"gene_name"] for i in common]
o=np.argsort([g1.loc[i,"log2FC"] for i in common]); common=[common[k] for k in o]; nmz=[nmz[k] for k in o]
fig,ax=plt.subplots(figsize=(6.6,5.2)); y=np.arange(len(common))
ax.axvline(0,color="#dcdcdc",lw=1,zorder=0)
for i,gid in enumerate(common):
    ax.plot([g1.loc[gid,"log2FC"],g2.loc[gid,"log2FC"]],[i,i],color="#dddddd",lw=.8,zorder=1)
ax.scatter([g1.loc[i,"log2FC"] for i in common],y,s=30,color="#2370cd",label="CD11b+ microglia",zorder=3,edgecolor="white",linewidth=.8)
ax.scatter([g2.loc[i,"log2FC"] for i in common],y,s=30,color="#00a888",label="ACSA-2+ astro/oligo",zorder=3,edgecolor="white",linewidth=.8)
ax.set_yticks(y); ax.set_yticklabels(nmz,fontsize=7); ax.set_xlabel("log2 fold change (Spp1 siRNA / NTC)")
ax.set_title("Cholesterol-biosynthesis genes: opposite direction in the two fractions",loc="left")
ax.legend(loc="lower right",fontsize=7.5)
fig.tight_layout()
for e in ("pdf","png"): fig.savefig(P(f"figures/skeptic/cholesterol_genes_both_fractions.{e}"),dpi=200,bbox_inches="tight")
plt.close(fig)
print("\nfigures written to figures/skeptic/")

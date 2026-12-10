#!/usr/bin/env python3
"""Phase 3b: response classes from the both-region models (primary per user decision), rules in notes/decisions.md.
Genes tested in both cell types only. Ambient-prone genes (paper Supp. Table 2 non-myeloid markers) get class 'ambient_prone'."""
import pathlib, numpy as np, pandas as pd
ROOT = pathlib.Path(__file__).resolve().parents[1]; TAB = ROOT / "results/tables"
SFX = "_bothregions"
rd = lambda k: pd.read_csv(TAB / f"DE_{k}{SFX}.tsv", sep="\t").set_index("gene")
mg, bam, it = rd("microglia"), rd("BAM"), rd("interaction")
g = mg.index.intersection(bam.index).intersection(it.index)
d = pd.DataFrame({"logFC_mg": mg.logFC, "SE_mg": mg.SE, "P_mg": mg.P, "FDR_mg": mg.FDR,
                  "logFC_bam": bam.logFC, "SE_bam": bam.SE, "P_bam": bam.P, "FDR_bam": bam.FDR,
                  "logFC_int": it.logFC, "P_int": it.P, "FDR_int": it.FDR}).loc[g]
amb = pd.read_csv(ROOT / "data/processed/pseudobulk/ambient_prone_genes.tsv", sep="\t", index_col=0)["ambient_source"]
d["ambient_prone"] = d.index.isin(amb.index)
Q, NOM, SMALL = 0.1, 0.05, 0.5     # FDR, nominal P, "near zero" |logFC| (log2) for specific classes
same = np.sign(d.logFC_mg) == np.sign(d.logFC_bam)
sig_mg, sig_bam, sig_int = d.FDR_mg < Q, d.FDR_bam < Q, d.FDR_int < Q
near0 = lambda l, se: (l.abs() < SMALL) & (l.abs() < 1.96 * se)   # small and 95% CI includes 0
conc = same & ((sig_mg & sig_bam) | (((sig_mg & (d.P_bam < NOM)) | (sig_bam & (d.P_mg < NOM))) & ~sig_int))
disc = ~same & sig_int & (d.P_mg < NOM) & (d.P_bam < NOM)
bam_spec = sig_bam & sig_int & near0(d.logFC_mg, d.SE_mg)
mg_spec = sig_mg & sig_int & near0(d.logFC_bam, d.SE_bam)
amb_cls = (sig_mg | sig_bam) & ~conc & ~disc & ~bam_spec & ~mg_spec & ~sig_int
cls = pd.Series("unchanged", index=d.index)
cls[sig_int & ~(disc | bam_spec | mg_spec)] = "interaction_other"
cls[amb_cls] = "ambiguous"
cls[bam_spec] = "BAM_specific"; cls[mg_spec] = "microglia_specific"; cls[disc] = "discordant"
cls[conc & (d.logFC_mg > 0)] = "concordant_up"; cls[conc & (d.logFC_mg < 0)] = "concordant_down"
d["class_raw"] = cls
d["class"] = np.where(d.ambient_prone & (cls != "unchanged"), "ambient_prone", cls)
d["ambient_source"] = amb.reindex(d.index).values
d = d.sort_values(["class", "P_int"])
d.reset_index().rename(columns={"index": "gene"}).to_csv(TAB / "03_gene_classes.tsv", sep="\t", index=False)
n = pd.crosstab(d["class_raw"], d["ambient_prone"], margins=True)
n.to_csv(TAB / "03_class_counts.tsv", sep="\t"); print(n)
for c in ["concordant_up", "concordant_down", "discordant", "BAM_specific", "microglia_specific", "interaction_other", "ambiguous", "ambient_prone"]:
    s = d[d["class"] == c]
    key = s.assign(m=np.minimum(s.P_mg, s.P_bam)).sort_values("m").head(20)
    print(f"{c} ({len(s)}):", ", ".join(f"{i}[mg {r.logFC_mg:+.2f}/bam {r.logFC_bam:+.2f}]" for i, r in key.iterrows()))

# robustness of classed genes: glial-ambient-adjusted both-region model; hippocampus-only primary signs
A = ROOT / "results/tables/de/decontX_ambient_min10_mc5"
for k, ab in [("microglia", "mg"), ("BAM", "bam"), ("interaction", "int")]:
    a = pd.read_csv(A / f"DE_{k}_bothregions.tsv", sep="\t").set_index("gene").reindex(d.index)
    d[f"logFC_{ab}_ambadj"] = a.logFC; d[f"FDR_{ab}_ambadj"] = a.FDR
    h = pd.read_csv(TAB / f"DE_{k}.tsv", sep="\t").set_index("gene").reindex(d.index)
    d[f"logFC_{ab}_hpc"] = h.logFC; d[f"P_{ab}_hpc"] = h.P
lab = d["class"]
d["robust_ambient"] = np.where(lab.isin(["concordant_up", "concordant_down"]),
    (np.sign(d.logFC_mg_ambadj) == np.sign(d.logFC_mg)) & (np.sign(d.logFC_bam_ambadj) == np.sign(d.logFC_bam)) & ((d.FDR_mg_ambadj < Q) | (d.FDR_bam_ambadj < Q)),
    np.where(lab.isin(["BAM_specific", "interaction_other"]), d.FDR_int_ambadj < Q, np.nan))
d["hpc_same_sign"] = (np.sign(d.logFC_mg_hpc) == np.sign(d.logFC_mg)) & (np.sign(d.logFC_bam_hpc) == np.sign(d.logFC_bam))
d.reset_index().rename(columns={"index": "gene"}).to_csv(TAB / "03_gene_classes.tsv", sep="\t", index=False)
r = d[~lab.isin(["unchanged"])].groupby("class").agg(n=("class", "size"), robust_ambient=("robust_ambient", "mean"), hpc_same_sign=("hpc_same_sign", "mean")).round(2)
r.to_csv(TAB / "03_class_robustness.tsv", sep="\t"); print(r)
print(d.loc[["APOE", "HDAC9", "HIF1A", "F13A1", "CD163", "RAB31", "PSD3", "AGFG1"], ["class", "logFC_mg", "logFC_bam", "logFC_mg_ambadj", "logFC_bam_ambadj", "FDR_mg_ambadj", "FDR_bam_ambadj", "logFC_mg_hpc", "logFC_bam_hpc", "robust_ambient"]].round(3).to_string())

"""Initial dataset assessment (README section 3). Reads facility counts/CPM and QC,
writes metadata, QC tests, purity panels, PCA/correlation inputs."""
import itertools, json, os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *

ann, cnt, cpm = load_matrix()
out = {}
# ---- matrix properties
out["n_genes_total_non_ERCC"] = int(len(ann))
out["gene_id_format"] = "Ensembl mouse ENSMUSG, unversioned" if ann.index.str.match(r"^ENSMUSG\d{11}$").all() else "mixed"
out["duplicated_gene_names"] = int(ann.gene_name.duplicated(keep=False).sum())
out["biotypes"] = ann.gene_biotype.value_counts().head(12).to_dict()
frac = (cnt.values % 1 != 0).sum()
out["fractional_count_entries"] = int(frac)
libsize = cnt.sum()
chk = (cnt / libsize * 1e6 - cpm).abs().max().max()
out["cpm_equals_count_over_column_total_max_abs_diff"] = float(chk)

# ---- metadata
ss = pd.read_csv(os.path.join(SG, "tables/sample_sheet.tsv"), sep="\t")
qc = pd.read_csv(os.path.join(SG, "01_QC/qc_metrics.tsv"), sep="\t")
meta = ss.merge(qc[["sample", "total_reads", "uniquely_mapped", "pct_unique", "pct_multi", "pct_unmapped", "assigned_counts",
                    "pct_assigned_of_unique", "genes_ge5", "pct_mito", "pct_ribo", "pct_rRNA", "pct_protein_coding", "pct_top20_genes",
                    "cpm_Xist", "cpm_Ddx3y", "cpm_Uty", "cpm_Kdm5d", "cpm_Eif2s3y"]], on="sample")
meta["animal_id"] = meta.treatment + "_mouse" + meta.replicate.astype(str)
meta["species"] = "Mus musculus"; meta["genotype"] = "5xFAD (lab records; transgene reads not countable with mouse-only reference)"
meta["age_at_harvest"] = "8 months"; meta["sex"] = "male (Xist~0, chrY genes expressed; user-confirmed)"
meta["intervention"] = np.where(meta.treatment == "Spp1", "Spp1-targeting L2-siRNA", "non-targeting control L2-siRNA")
meta["dose_route"] = "15 nmol, single ICV injection at 6 months"; meta["duration"] = "2 months (injection to harvest)"
meta["prep"] = np.where(meta.fraction == "CD11b", "whole brain, warm enzymatic dissociation, CD11b+ MACS",
                        "whole brain, warm enzymatic dissociation, ACSA-2+ MACS of CD11b-depleted flow-through")
meta["batch"] = "not recorded (single facility run 55ZS67; all libraries re-sequenced 'rerun')"
meta["library_size_counted"] = meta["sample"].map(libsize)
meta["genes_detected_cpm_ge1"] = meta["sample"].map((cpm >= 1).sum())
meta["metadata_source"] = "sample_sheet.tsv + facility QC; design facts user-confirmed per CONTEXT.md"
meta.to_csv(P("metadata/sample_metadata.tsv"), sep="\t", index=False)

# ---- QC metric vs treatment (CD11b), exact permutation over the 20 relabelings
m = meta[meta.fraction == "CD11b"].set_index("sample").loc[CD11B]
y = (m.treatment == "Spp1").values
rows = []
metrics = ["total_reads", "library_size_counted", "pct_unique", "pct_multi", "pct_unmapped", "pct_assigned_of_unique", "genes_ge5",
           "genes_detected_cpm_ge1", "pct_mito", "pct_ribo", "pct_rRNA", "pct_protein_coding", "pct_top20_genes"]
combos = [np.isin(np.arange(6), c) for c in itertools.combinations(range(6), 3)]
for k in metrics:
    v = m[k].astype(float).values
    obs = v[y].mean() - v[~y].mean()
    null = np.array([v[c].mean() - v[~c].mean() for c in combos])
    p = (np.abs(null) >= abs(obs) - 1e-12).mean()
    sep = (v[y].min() > v[~y].max()) or (v[y].max() < v[~y].min())
    rows.append(dict(metric=k, NTC_mean=v[~y].mean(), Spp1_mean=v[y].mean(), diff=obs, exact_perm_p_two_sided=p,
                     complete_separation=sep, NTC_values=";".join(f"{x:.4g}" for x in v[~y]), Spp1_values=";".join(f"{x:.4g}" for x in v[y])))
qcT = pd.DataFrame(rows)
qcT.to_csv(P("results/differential_expression/qc_metric_vs_treatment_CD11b.tsv"), sep="\t", index=False)

# ---- purity / contamination panels (frozen CONTAM + BAM + homeostatic)
sets_long = pd.read_csv(P("gene_sets/hypothesis_gene_sets_long.tsv"), sep="\t")
pan = sets_long[sets_long.module.str.startswith(("CT_", "ST_BAM", "ST_homeostatic_brief", "ST_stress", "ST_glucocorticoid"))]
prow = []
for mod, g in pan.groupby("module"):
    ids = [i for i in g.ensembl_gene_id if i in cpm.index]
    for s in CD11B + ACSA2:
        prow.append(dict(panel=mod, sample=s, fraction="CD11b" if s in CD11B else "ACSA2", treatment=GROUP[s],
                         cpm_sum=cpm.loc[ids, s].sum(), pct_of_library=cpm.loc[ids, s].sum() / 1e4))
pT = pd.DataFrame(prow)
pT.to_csv(P("results/microglial_states/purity_marker_panels_per_sample.tsv"), sep="\t", index=False)
pw = pT[pT.fraction == "CD11b"].pivot(index="panel", columns="sample", values="cpm_sum")[CD11B]
pw["NTC_mean"] = pw[CD11B[:3]].mean(1); pw["Spp1_mean"] = pw[CD11B[3:]].mean(1)
pw["ratio_Spp1_over_NTC"] = pw.Spp1_mean / pw.NTC_mean
pw["complete_separation"] = [(r[CD11B[3:]].min() > r[CD11B[:3]].max()) or (r[CD11B[3:]].max() < r[CD11B[:3]].min()) for _, r in pw.iterrows()]
pw.to_csv(P("results/microglial_states/purity_marker_panels_CD11b_summary.tsv"), sep="\t")
# earlier deconvolution (verified to exist; reproduced as-is)
dec = pd.read_csv(os.path.join(SG, "02_purity_celltyping/deconvolution_rna_share_pct_median.tsv"), sep="\t")
dec.to_csv(P("metadata/prior_deconvolution_rna_share_pct_median.tsv"), sep="\t", index=False)

# ---- Spp1 and key genes
key = ["Spp1", "P2ry12", "Tmem119", "Cx3cr1", "Sall1", "Hexb", "Gpr34", "Apoe", "Trem2", "Lpl", "Cst7", "Clec7a", "Itgax", "Axl", "Cd9", "Gpnmb",
       "Itgam", "Ptprc", "Csf1r", "Aif1", "Mrc1", "Lyve1", "Gfap", "Aqp4", "Plp1", "Mbp", "Snap25", "Cldn5", "Ttr", "Hbb-bs", "Xist", "Ddx3y"]
kid = {ann.index[ann.gene_name == g][0]: g for g in key if (ann.gene_name == g).any()}
kc = cpm.loc[list(kid), CD11B + ACSA2].rename(index=kid)
kc.to_csv(P("results/differential_expression/key_gene_cpm_all_libraries.tsv"), sep="\t")

# ---- PCA / correlation (CD11b): log2(CPM+1), genes CPM>=1 in >=3 libs
c = cpm[CD11B]; keep = (c >= 1).sum(1) >= 3
lg = np.log2(c[keep] + 1)
top = lg.var(1).sort_values(ascending=False).index[:1000]
X = (lg.loc[top].T - lg.loc[top].T.mean())
U, S, Vt = np.linalg.svd(X.values, full_matrices=False)
ve = S ** 2 / (S ** 2).sum()
pcs = pd.DataFrame(U * S, index=CD11B, columns=[f"PC{i+1}" for i in range(6)])
pcs["treatment"] = [GROUP[s] for s in CD11B]
pcs.to_csv(P("results/differential_expression/pca_CD11b_log2cpm_top1000.tsv"), sep="\t")
pd.Series(ve, index=pcs.columns[:6]).to_csv(P("results/differential_expression/pca_CD11b_variance_explained.tsv"), sep="\t", header=["var_explained"])
cor = np.corrcoef(lg.T.values); pd.DataFrame(cor, index=CD11B, columns=CD11B).to_csv(P("results/differential_expression/sample_correlation_CD11b_pearson_log2cpm.tsv"), sep="\t")
# PC association with treatment and QC
assoc = []
for i in range(5):
    pc = pcs[f"PC{i+1}"].values
    for k in ["pct_unmapped", "pct_assigned_of_unique", "pct_mito", "library_size_counted"]:
        assoc.append(dict(PC=f"PC{i+1}", var_explained=ve[i], covariate=k, pearson_r=np.corrcoef(pc, m[k].astype(float))[0, 1]))
    obs = pc[y].mean() - pc[~y].mean(); null = np.array([pc[cc].mean() - pc[~cc].mean() for cc in combos])
    assoc.append(dict(PC=f"PC{i+1}", var_explained=ve[i], covariate="treatment (exact perm p)", pearson_r=np.nan,
                      perm_p=(np.abs(null) >= abs(obs) - 1e-12).mean()))
    for pnl in ["CT_astrocyte", "ST_BAM", "CT_endothelial", "CT_oligodendrocyte", "ST_stress_exvivo_activation", "ST_glucocorticoid_stress"]:
        assoc.append(dict(PC=f"PC{i+1}", var_explained=ve[i], covariate=pnl + " cpm_sum", pearson_r=np.corrcoef(pc, pw.loc[pnl, CD11B].values)[0, 1]))
pd.DataFrame(assoc).to_csv(P("results/differential_expression/pca_CD11b_pc_associations.tsv"), sep="\t", index=False)

inv = pd.DataFrame([
    ("sorted_glia_55ZS67/data/55ZS67-expression-matrix.tsv.gz", "facility gene-level counts (fractional, multimapper-weighted) and CPM; 12 libraries; ERCC rows dropped", "used (primary input)"),
    ("sorted_glia_55ZS67/tables/sample_sheet.tsv", "sample -> treatment, fraction, replicate, sex call", "used"),
    ("sorted_glia_55ZS67/01_QC/qc_metrics.tsv", "facility mapping stats + derived QC", "used"),
    ("sorted_glia_55ZS67/data/55ZS67-mapping-stats-reads.csv", "facility mapping stats", "cross-checked"),
    ("sorted_glia_55ZS67/02_purity_celltyping/*", "earlier marker/deconvolution purity estimates (CELLxGENE Census reference)", "re-used for purity context; independently re-checked with frozen marker panels"),
    ("sorted_glia_55ZS67/tables/CD11b_microglia_intrinsic_genes.tsv", "earlier per-gene carry-over flag", "used as a sensitivity filter"),
    ("sorted_glia_55ZS67/data/h.all.v7.0.symbols.gmt", "MSigDB Hallmark v7.0 human symbols (GSEApy test-data mirror)", "used for global enrichment"),
    ("data/VT3YXB-expression-matrix.tsv", "dura companion dataset", "not used (different tissue; genotype confounded with processing)"),
    ("FASTQ/BAM", "raw reads", "NOT AVAILABLE: gene-body coverage, transgene reads and re-quantification impossible"),
], columns=["file", "content", "use"])
inv.to_csv(P("metadata/data_inventory.tsv"), sep="\t", index=False)
json.dump(out, open(P("metadata/matrix_properties.json"), "w"), indent=1, default=str)
print(json.dumps(out, indent=1, default=str))
print(qcT[["metric", "NTC_mean", "Spp1_mean", "exact_perm_p_two_sided", "complete_separation"]].to_string())
print(pw[["NTC_mean", "Spp1_mean", "ratio_Spp1_over_NTC", "complete_separation"]].round(2).to_string())
print(kc.loc[["Spp1", "P2ry12", "Tmem119", "Apoe", "Trem2", "Itgam", "Mrc1", "Gfap", "Plp1", "Snap25", "Cldn5"], CD11B].round(1).to_string())
print(pd.DataFrame(assoc).query("PC in ['PC1','PC2','PC3']").round(3).to_string())

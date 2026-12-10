"""Phase 4.5: is the AD-down hypoxia / TNFa-NFkB program explained by post-mortem interval, age or sex?
Per pseudobulk sample: logCPM (decontX layer), z-scored per gene within cell type x region, mean over genes of
HALLMARK_HYPOXIA and HALLMARK_TNFA_SIGNALING_VIA_NFKB (MSigDB, exported by 22_gsea.R run's msigdbr) restricted to the
genes in the DE universe of that cell type. OLS score ~ diagnosis + pmi_h (+ age, sex, region), donor-clustered SEs
for both-region fits. Output: results/tables/04_stress_score_samples.tsv, 04_stress_score_models.tsv."""
import pathlib, json
import numpy as np, pandas as pd, statsmodels.formula.api as smf
root = pathlib.Path(__file__).resolve().parents[1]; tab = root / "results/tables"
pb = pd.read_csv(root / "data/processed/pseudobulk/pb_decontX.tsv.gz", sep="\t", index_col=0)
cd = pd.read_csv(root / "data/processed/pseudobulk/pb_coldata.tsv", sep="\t").set_index("sample")
sets = pd.read_csv(tab / "gsea/hallmark_sets_for_scores.tsv", sep="\t")
cd = cd[cd.n_nuclei >= 10]
lcpm = np.log2(pb[cd.index] / pb[cd.index].sum() * 1e6 + 1)
rows, fits = [], []
for ct in ["microglia", "BAM"]:
    univ = set(pd.read_csv(tab / f"DE_{ct}_bothregions.tsv", sep="\t").gene)
    s = cd[cd.celltype == ct]
    for gsn, g in sets.groupby("gs_name"):
        genes = sorted(set(g.gene_symbol) & univ & set(lcpm.index))
        x = lcpm.loc[genes, s.index]
        xt = x.T; grp = xt.groupby(s.region)
        z = ((xt - grp.transform("mean")) / (grp.transform("std") + 1e-9)).T
        sc = z.mean()
        df = s.assign(score=sc, set=gsn, n_genes=len(genes))
        rows.append(df.reset_index())
        for name, sub, f in [("hippocampus", df[df.region == "Hippocampus"], "score ~ C(diagnosis, Treatment('NCI')) + pmi_h"),
                             ("hippocampus_age_sex", df[df.region == "Hippocampus"], "score ~ C(diagnosis, Treatment('NCI')) + pmi_h + age + C(sex)"),
                             ("hippocampus_pmi_only", df[df.region == "Hippocampus"], "score ~ pmi_h"),
                             ("bothregions", df, "score ~ C(diagnosis, Treatment('NCI')) + pmi_h + C(region)")]:
            m = smf.ols(f, sub).fit(cov_type="cluster", cov_kwds={"groups": pd.factorize(sub.donor)[0]}) if name == "bothregions" else smf.ols(f, sub).fit()
            for term in m.params.index:
                if term == "Intercept": continue
                fits.append(dict(celltype=ct, set=gsn, model=name, term=term, coef=m.params[term], se=m.bse[term], p=m.pvalues[term], n=int(m.nobs)))
S = pd.concat(rows); F = pd.DataFrame(fits)
S[["sample", "celltype", "donor", "region", "diagnosis", "pmi_h", "age", "sex", "set", "n_genes", "score"]].to_csv(tab / "04_stress_score_samples.tsv", sep="\t", index=False)
F.to_csv(tab / "04_stress_score_models.tsv", sep="\t", index=False)
# donor-level PMI by diagnosis
dm = pd.read_csv(root / "data/processed/donor_metadata.tsv", sep="\t"); dm["dx"] = np.where(dm.donor.str.startswith("AD"), "AD", "NCI")
print(dm.groupby("dx")[["pmi_h", "age"]].describe().T.round(1))
from scipy.stats import mannwhitneyu
print("PMI AD vs NCI MWU p =", mannwhitneyu(*[g.pmi_h.dropna() for _, g in dm.groupby("dx")]).pvalue)
pd.set_option("display.width", 200); print(F[F.term != "C(sex)[T.M]"].round(4).to_string())

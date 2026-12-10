"""Phase 7d: replication of Yang et al. (this study) in SEA-AD MTG.
(1) Gene-level: Spearman of logFC (SEA-AD binary AD vs CTRL, and ADNC trend) vs Yang both-region logFC per model; sign agreement of Phase 3 class genes
    (binomial test vs 0.5); same for the celltype x diagnosis interaction.
(2) Agonal test: per-donor microglia/BAM program scores (Hallmark hypoxia, TNFa-NFkB; Sun MG0, MG7) vs brain pH, RIN, PMI, ADNC (Spearman; OLS with pH+RIN).
Outputs results/tables/07_seaad_replication.tsv, 07_seaad_class_replication.tsv, 07_seaad_agonal_scores.tsv, 07_seaad_agonal_tests.tsv."""
import pathlib, numpy as np, pandas as pd, statsmodels.formula.api as smf
from scipy.stats import spearmanr, binomtest
root = pathlib.Path(__file__).resolve().parents[1]; tab = root / "results/tables"; sd = tab / "seaad"
cls = pd.read_csv(tab / "03_gene_classes.tsv", sep="\t").set_index("gene")
Y = {k: pd.read_csv(tab / f"DE_{k}_bothregions.tsv", sep="\t").drop_duplicates("gene").set_index("gene") for k in ["microglia", "BAM", "interaction"]}
rows, crow = [], []
for cv in ["base", "agonal"]:
    for k in ["microglia", "BAM", "interaction"]:
        for con in ["binary", "adnc"]:
            f = sd / cv / f"DE_{k}_{con}.tsv"
            if not f.exists(): continue
            S = pd.read_csv(f, sep="\t").drop_duplicates("gene").set_index("gene"); g = S.index.intersection(Y[k].index)
            r = spearmanr(Y[k].loc[g, "logFC"], S.loc[g, "logFC"])
            sigY = Y[k].loc[g][Y[k].loc[g, "FDR"] < 0.1].index
            rows.append(dict(covset=cv, model=k, contrast=con, n_shared=len(g), spearman_logFC=r[0], p=r[1], n_yang_FDR01=len(sigY),
                             sign_agree_yang_FDR01=(np.sign(Y[k].loc[sigY, "logFC"]) == np.sign(S.loc[sigY, "logFC"])).mean() if len(sigY) else np.nan,
                             seaad_FDR01=(S.FDR < 0.1).sum()))
            if k == "interaction": continue
            col = "logFC_mg" if k == "microglia" else "logFC_bam"
            for c in ["concordant_up", "concordant_down", "BAM_specific", "interaction_other"]:
                gg = cls.index[cls["class"] == c].intersection(S.index)
                if not len(gg): continue
                agree = int((np.sign(cls.loc[gg, col]) == np.sign(S.loc[gg, "logFC"])).sum())
                crow.append(dict(covset=cv, model=k, contrast=con, cls=c, n=len(gg), same_sign=agree, frac=agree / len(gg), binom_p=binomtest(agree, len(gg), 0.5, alternative="greater").pvalue,
                                 seaad_P05_same_sign=int(((np.sign(cls.loc[gg, col]) == np.sign(S.loc[gg, "logFC"])) & (S.loc[gg, "P"] < 0.05)).sum()),
                                 genes=",".join(f"{x}({S.loc[x,'logFC']:+.2f})" for x in gg)))
R = pd.DataFrame(rows); CL = pd.DataFrame(crow)
R.to_csv(tab / "07_seaad_replication.tsv", sep="\t", index=False); CL.to_csv(tab / "07_seaad_class_replication.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 120)
print(R.round(3).to_string()); print(CL.drop(columns="genes").round(3).to_string())
# agonal scores
pb = pd.read_csv(root / "data/processed/seaad/pb_counts.tsv.gz", sep="\t", index_col=0)
D = pd.read_csv(sd / "base/seaad_donor_samples.tsv", sep="\t")
hall = pd.read_csv(tab / "gsea/hallmark_sets_for_scores.tsv", sep="\t"); sig = pd.read_csv(root / "resources/signatures/signatures_long.tsv", sep="\t")
sets = {"hypoxia": set(hall[hall.gs_name == "HALLMARK_HYPOXIA"].gene_symbol), "tnfa_nfkb": set(hall[hall.gs_name == "HALLMARK_TNFA_SIGNALING_VIA_NFKB"].gene_symbol),
        "MG0_homeostatic": set(sig[sig.signature == "Sun2023_MG0_markers"].gene), "MG7_glycolytic": set(sig[sig.signature == "Sun2023_MG7_markers"].gene)}
cdr = pd.read_csv(root / "data/processed/seaad/pb_coldata.tsv", sep="\t")
out, tests = [], []
for ct, s in D.groupby("celltype"):
    cols = {r.sample: cdr[(cdr["Donor ID"] == r.donor) & (cdr.celltype == ct)]["sample"].tolist() for r in s.itertuples()}
    M = pd.DataFrame({k: pb[v].sum(1) for k, v in cols.items()})
    lc = np.log2(M / M.sum() * 1e6 + 1); lc = lc[(M > 0).mean(1) >= 0.5]; z = lc.sub(lc.mean(1), axis=0).div(lc.std(1) + 1e-9, axis=0)
    sc = pd.DataFrame({k: z.loc[z.index.intersection(list(v))].mean() for k, v in sets.items()})
    df = s.set_index("sample")[["donor", "celltype", "adnc_n", "group", "ph_n", "rin_n", "pmi", "age_n", "sex", "n_nuclei"]].join(sc); df["pmi"] = pd.to_numeric(df.pmi, errors="coerce")
    out.append(df)
    for k in sets:
        for v in ["ph_n", "rin_n", "pmi", "adnc_n", "age_n"]:
            d = df[[k, v]].dropna(); r = spearmanr(d[k], d[v]); tests.append(dict(celltype=ct, score=k, vs=v, n=len(d), spearman=r[0], p=r[1], model="spearman"))
        d = df.dropna(subset=[k, "adnc_n", "ph_n", "rin_n", "pmi", "age_n"])
        for form in [f"{k} ~ adnc_n + age_n + C(sex) + pmi", f"{k} ~ adnc_n + age_n + C(sex) + pmi + ph_n + rin_n"]:
            m = smf.ols(form, d).fit()
            for term in ["adnc_n", "ph_n", "rin_n"]:
                if term in m.params: tests.append(dict(celltype=ct, score=k, vs=term, n=int(m.nobs), coef=m.params[term], p=m.pvalues[term], model=form.split("~")[1].strip()))
A = pd.concat(out); A.to_csv(tab / "07_seaad_agonal_scores.tsv", sep="\t"); T = pd.DataFrame(tests); T.to_csv(tab / "07_seaad_agonal_tests.tsv", sep="\t", index=False)
print(T.round(4).to_string())

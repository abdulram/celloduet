"""Phase 6b: progression angle (descriptive; n is small).
(1) Hippocampus vs cortex AD effects: Spearman of logFC (hpc-only vs cortex-only models) per cell type, and sign agreement for class genes.
(2) Per-sample program scores (region-wise z of logCPM, mean over genes) for: Phase 3 concordant_up minus concordant_down genes ('AD class score'),
    Sun 2023 MG0 homeostatic and MG7 glycolytic markers, Hallmark hypoxia. Groups: NCI amyloid- (NCI 1,3,6,8), NCI amyloid+ (NCI 2,5,7; Supp. Table 1),
    AD (by Braak where reported). NCI 4 (amyloid not reported) is its own group. Leave-one-donor-out caveat: class genes were selected on these donors
    (AD vs NCI), so AD-vs-NCI score differences are circular; the NCI amyloid+ vs amyloid- comparison is not directly selected for.
Outputs results/tables/06_region_concordance.tsv, 06_program_scores.tsv, 06_program_score_tests.tsv; figure 06_program_scores."""
import pathlib, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.stats import spearmanr, mannwhitneyu
root = pathlib.Path(__file__).resolve().parents[1]; tab = root / "results/tables"; fig = root / "results/figures"
cls = pd.read_csv(tab / "03_gene_classes.tsv", sep="\t").set_index("gene")["class"]
rows = []
for ct in ["microglia", "BAM"]:
    h = pd.read_csv(tab / f"DE_{ct}.tsv", sep="\t").drop_duplicates("gene").set_index("gene"); c = pd.read_csv(tab / f"region/DE_{ct}_cortex.tsv", sep="\t").set_index("gene")
    g = h.index.intersection(c.index); r = spearmanr(h.loc[g, "logFC"], c.loc[g, "logFC"])
    k = cls.index[cls.isin(["concordant_up", "concordant_down", "BAM_specific", "interaction_other"])].intersection(g)
    rows.append(dict(celltype=ct, n_genes=len(g), spearman_hpc_vs_ctx=r[0], p=r[1], class_genes=len(k), class_same_sign=(np.sign(h.loc[k, "logFC"]) == np.sign(c.loc[k, "logFC"])).mean()))
RC = pd.DataFrame(rows); RC.to_csv(tab / "06_region_concordance.tsv", sep="\t", index=False); print(RC.round(3))
pb = pd.read_csv(root / "data/processed/pseudobulk/pb_decontX.tsv.gz", sep="\t", index_col=0)
cd = pd.read_csv(root / "data/processed/pseudobulk/pb_coldata.tsv", sep="\t").set_index("sample"); cd = cd[cd.n_nuclei >= 10]
dm = pd.read_csv(root / "data/processed/donor_metadata.tsv", sep="\t").set_index("donor")
sig = pd.read_csv(root / "resources/signatures/signatures_long.tsv", sep="\t")
hall = pd.read_csv(tab / "gsea/hallmark_sets_for_scores.tsv", sep="\t")
sets = {"AD_class_up": set(cls.index[cls == "concordant_up"]), "AD_class_down": set(cls.index[cls == "concordant_down"]),
        "Sun_MG0_homeostatic": set(sig[sig.signature == "Sun2023_MG0_markers"].gene), "Sun_MG7_glycolytic": set(sig[sig.signature == "Sun2023_MG7_markers"].gene),
        "Hallmark_hypoxia": set(hall[hall.gs_name == "HALLMARK_HYPOXIA"].gene_symbol)}
lc = np.log2(pb[cd.index] / pb[cd.index].sum() * 1e6 + 1)
def grp(d):
    if d.startswith("AD"): b = dm.loc[d, "braak"]; return f"AD (Braak {b})" if isinstance(b, str) and b not in ("NR", "") else "AD (Braak n/r)"
    a = dm.loc[d, "amyloid_any"]; return "NCI amyloid+" if a == "Yes" else ("NCI amyloid-" if a == "No" else "NCI amyloid n/r")
S = []
for (ct, rg), s in cd.groupby(["celltype", "region"]):
    x = lc[s.index]; x = x[(pb.loc[x.index, s.index] > 0).mean(1) >= 0.5]
    z = x.sub(x.mean(1), axis=0).div(x.std(1) + 1e-9, axis=0)
    sc = {k: z.loc[z.index.intersection(list(v))].mean() for k, v in sets.items()}
    df = pd.DataFrame(sc); df["AD_class_score"] = df.AD_class_up - df.AD_class_down
    df = df.join(s[["donor", "diagnosis", "celltype", "region"]]); df["group"] = df.donor.map(grp); S.append(df)
S = pd.concat(S).reset_index(); S.to_csv(tab / "06_program_scores.tsv", sep="\t", index=False)
T = []
for (ct, rg), s in S.groupby(["celltype", "region"]):
    for k in ["AD_class_score", "Sun_MG0_homeostatic", "Sun_MG7_glycolytic", "Hallmark_hypoxia"]:
        a = s[s.group == "NCI amyloid+"][k]; b = s[s.group == "NCI amyloid-"][k]; ad = s[s.diagnosis == "AD"][k]
        T.append(dict(celltype=ct, region=rg, score=k, mean_NCI_amyloid_neg=b.mean(), mean_NCI_amyloid_pos=a.mean(), mean_AD=ad.mean(), n_neg=len(b), n_pos=len(a), n_AD=len(ad),
                      p_amyloid_pos_vs_neg=mannwhitneyu(a, b).pvalue if len(a) and len(b) else np.nan))
T = pd.DataFrame(T); T.to_csv(tab / "06_program_score_tests.tsv", sep="\t", index=False); pd.set_option("display.width", 220); print(T.round(3).to_string())
hp = S[S.region == "Hippocampus"]; order = ["NCI amyloid-", "NCI amyloid n/r", "NCI amyloid+", "AD (Braak n/r)", "AD (Braak III)", "AD (Braak IV)", "AD (Braak VI)"]
f, axs = plt.subplots(2, 3, figsize=(12, 6.5), sharex=True)
for i, ct in enumerate(["microglia", "BAM"]):
    for j, k in enumerate(["AD_class_score", "Sun_MG0_homeostatic", "Sun_MG7_glycolytic"]):
        ax = axs[i, j]; s = hp[hp.celltype == ct]
        for xi, gname in enumerate(order):
            v = s[s.group == gname]
            ax.scatter(np.full(len(v), xi) + np.random.default_rng(1).uniform(-.12, .12, len(v)), v[k], c="#c0392b" if gname.startswith("AD") else "#2c7fb8", s=28)
            for _, r in v.iterrows(): ax.annotate(r.donor.replace(" ", ""), (xi + .15, r[k]), fontsize=6)
        ax.set_title(f"{ct}: {k}", fontsize=9); ax.axhline(0, c="grey", lw=.5)
        ax.set_xticks(range(len(order)), order, rotation=40, ha="right", fontsize=7)
f.suptitle("Hippocampus program scores by pathology group (descriptive; AD_class_score is circular for AD vs NCI)", fontsize=10); f.tight_layout()
for e in ["pdf", "png"]: f.savefig(fig / f"06_program_scores.{e}", dpi=200)

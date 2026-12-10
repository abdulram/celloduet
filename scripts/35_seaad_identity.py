"""Phase 7e: replicate the 'BAM identity convergence' test (54_bam_identity.py) in SEA-AD MTG.
Baseline identity axis = mean (BAM - microglia) logCPM over control donors (group CTRL) with both cell types; Spearman with SEA-AD BAM AD logFC
(binary and ADNC) and with the interaction logFC. Also: microglial-marker logCPM in BAM pseudobulks vs ADNC, and the Yang identity axis applied to SEA-AD.
Output results/tables/07_seaad_identity.tsv"""
import pathlib, numpy as np, pandas as pd
from scipy.stats import spearmanr
root = pathlib.Path(__file__).resolve().parents[1]; tab = root / "results/tables"; sd = tab / "seaad/base"
pb = pd.read_csv(root / "data/processed/seaad/pb_counts.tsv.gz", sep="\t", index_col=0)
cdr = pd.read_csv(root / "data/processed/seaad/pb_coldata.tsv", sep="\t")
D = pd.read_csv(sd / "seaad_donor_samples.tsv", sep="\t")
M = pd.DataFrame({r.sample: pb[cdr[(cdr["Donor ID"] == r.donor) & (cdr.celltype == r.celltype)]["sample"]].sum(1) for r in D.itertuples()})
lc = np.log2(M / M.sum() * 1e6 + 1)
ctrl = D[D.group == "CTRL"].pivot(index="donor", columns="celltype", values="sample").dropna()
base = pd.concat([lc[r.BAM] - lc[r.microglia] for r in ctrl.itertuples()], axis=1).mean(1)
rows = []
for con in ["binary", "adnc"]:
    for k in ["BAM", "interaction", "microglia"]:
        S = pd.read_csv(sd / f"DE_{k}_{con}.tsv", sep="\t").set_index("gene"); g = S.index.intersection(base.index)
        r = spearmanr(base[g], S.loc[g, "logFC"]); rows.append(dict(test=f"SEA-AD {k} {con} logFC vs SEA-AD baseline BAM-MG (CTRL, n={len(ctrl)})", n=len(g), rho=r[0], p=r[1]))
# Yang baseline axis applied to SEA-AD interaction
yb = pd.read_csv(tab / "08_bam_identity.tsv", sep="\t")
mgm = ["P2RY12", "CX3CR1", "TMEM119", "SALL1"]
b = D[D.celltype == "BAM"].copy(); b["mg_marker_logCPM"] = lc.loc[mgm, b["sample"]].mean().values
r = spearmanr(b.mg_marker_logCPM, b.adnc_n, nan_policy="omit"); rows.append(dict(test="SEA-AD BAM pseudobulk microglial-marker logCPM vs ADNC", n=len(b), rho=r[0], p=r[1]))
R = pd.DataFrame(rows); R.to_csv(tab / "07_seaad_identity.tsv", sep="\t", index=False); pd.set_option("display.width", 200); pd.set_option("display.max_colwidth", 100); print(R.round(4).to_string())
# --- cross-cohort test (removes regression-to-the-mean circularity: baseline and logFC from independent donors) ---
ypb = pd.read_csv(root / "data/processed/pseudobulk/pb_decontX.tsv.gz", sep="\t", index_col=0)
ycd = pd.read_csv(root / "data/processed/pseudobulk/pb_coldata.tsv", sep="\t").set_index("sample"); ycd = ycd[ycd.n_nuclei >= 10]
ylc = np.log2(ypb[ycd.index] / ypb[ycd.index].sum() * 1e6 + 1)
yn = ycd[ycd.diagnosis == "NCI"].reset_index().pivot_table(index=["donor", "region"], columns="celltype", values="sample", aggfunc="first").dropna()
ybase = pd.concat([ylc[r.BAM] - ylc[r.microglia] for r in yn.itertuples()], axis=1).mean(1)
rows2 = []
for con in ["binary", "adnc"]:
    for k in ["BAM", "interaction", "microglia"]:
        S = pd.read_csv(sd / f"DE_{k}_{con}.tsv", sep="\t").set_index("gene"); g = S.index.intersection(ybase.index)
        r = spearmanr(ybase[g], S.loc[g, "logFC"]); rows2.append(dict(test=f"SEA-AD {k} {con} logFC vs YANG baseline BAM-MG (NCI)", n=len(g), rho=r[0], p=r[1]))
for k in ["BAM", "interaction", "microglia"]:
    Y = pd.read_csv(tab / f"DE_{k}_bothregions.tsv", sep="\t").drop_duplicates("gene").set_index("gene"); g = Y.index.intersection(base.index)
    r = spearmanr(base[g], Y.loc[g, "logFC"]); rows2.append(dict(test=f"YANG {k} both-region logFC vs SEA-AD baseline BAM-MG (CTRL)", n=len(g), rho=r[0], p=r[1]))
R = pd.concat([R, pd.DataFrame(rows2)]); R.to_csv(tab / "07_seaad_identity.tsv", sep="\t", index=False); print(pd.DataFrame(rows2).round(4).to_string())
# --- independent SEA-AD baseline: donors excluded from the binary contrast (group NaN), with both cell types ---
oth = D[D.group.isna()].pivot(index="donor", columns="celltype", values="sample").dropna()
obase = pd.concat([lc[r.BAM] - lc[r.microglia] for r in oth.itertuples()], axis=1).mean(1)
rows3 = []
g = ybase.index.intersection(base.index); r = spearmanr(ybase[g], base[g]); rows3.append(dict(test="agreement: YANG baseline vs SEA-AD CTRL baseline", n=len(g), rho=r[0], p=r[1]))
g = obase.index.intersection(base.index); r = spearmanr(obase[g], base[g]); rows3.append(dict(test=f"agreement: SEA-AD non-contrast-donor baseline (n={len(oth)}) vs SEA-AD CTRL baseline", n=len(g), rho=r[0], p=r[1]))
for k in ["BAM", "interaction", "microglia"]:
    S = pd.read_csv(sd / f"DE_{k}_binary.tsv", sep="\t").set_index("gene"); g = S.index.intersection(obase.index)
    r = spearmanr(obase[g], S.loc[g, "logFC"]); rows3.append(dict(test=f"SEA-AD {k} binary logFC vs SEA-AD INDEPENDENT baseline (non-contrast donors, n={len(oth)})", n=len(g), rho=r[0], p=r[1]))
R = pd.concat([R, pd.DataFrame(rows3)]); R.to_csv(tab / "07_seaad_identity.tsv", sep="\t", index=False); print(pd.DataFrame(rows3).round(4).to_string())

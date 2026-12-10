#!/usr/bin/env python3
"""Phase 2e: method agreement + LODO sign stability; writes final results/tables/DE_{microglia,BAM,interaction}.tsv
(primary = decontX layer, ~ diagnosis + sex + age, hippocampus, min 10 nuclei)."""
import pathlib, numpy as np, pandas as pd
from scipy.stats import spearmanr
ROOT = pathlib.Path(__file__).resolve().parents[1]; DE = ROOT / "results/tables/de"; TAB = ROOT / "results/tables"
P = DE / "decontX_base_min10_mc5"
rd = lambda p: pd.read_csv(p, sep="\t").set_index("gene")
prim = {k: rd(P / f"DE_{k}.tsv") for k in ["microglia", "BAM", "interaction"]}
amb = pd.read_csv(ROOT / "data/processed/pseudobulk/ambient_prone_genes.tsv", sep="\t", index_col=0)["ambient_source"]
amb_sens = {k: rd(DE / "decontX_ambient_min10_mc5" / f"DE_{k}.tsv") for k in prim if (DE / "decontX_ambient_min10_mc5" / f"DE_{k}.tsv").exists()}
for k in prim:
    prim[k]["ambient_prone"] = prim[k].index.isin(amb.index); prim[k]["ambient_source"] = amb.reindex(prim[k].index).values
    if k in amb_sens:
        prim[k]["logFC_ambientadj"] = amb_sens[k].logFC.reindex(prim[k].index); prim[k]["FDR_ambientadj"] = amb_sens[k].FDR.reindex(prim[k].index)
# LODO sign stability (hippocampus)
lodo_dirs = sorted(DE.glob("decontX_base_min10_mc5_drop_*"))
for k in ["microglia", "BAM", "interaction"]:
    base = prim[k]; signs, sig = [], []
    for d in lodo_dirs:
        f = d / f"DE_{k}.tsv"
        if not f.exists(): continue
        r = rd(f).reindex(base.index)
        signs.append(np.sign(r.logFC) == np.sign(base.logFC)); sig.append(r.FDR < 0.1)
    if signs:
        S = pd.concat(signs, axis=1); base["lodo_sign_stability"] = S.mean(1).round(3)
        base["lodo_n_runs"] = S.notna().sum(1); base["lodo_frac_FDR0.1"] = pd.concat(sig, axis=1).mean(1).round(3)
    base.reset_index().to_csv(TAB / f"DE_{k}.tsv", sep="\t", index=False)
    rd(P / f"DE_{k}_bothregions.tsv").reset_index().to_csv(TAB / f"DE_{k}_bothregions.tsv", sep="\t", index=False)
# method agreement
rows = []
def comp(name, k, other, lfc_col="logFC", fdr_col="FDR"):
    a = prim[k]; o = other.reindex(a.index).dropna(subset=[lfc_col])
    a = a.loc[o.index]; sa = a.FDR < 0.1; so = o[fdr_col] < 0.1
    top = a.nsmallest(200, "P").index
    rows.append(dict(cell_or_test=k, comparison=name, n_genes=len(o), spearman_logFC=spearmanr(a.logFC, o[lfc_col])[0],
        sign_agree_all=(np.sign(a.logFC) == np.sign(o[lfc_col])).mean(),
        sign_agree_top200=(np.sign(a.loc[top, "logFC"]) == np.sign(o.loc[top, lfc_col])).mean(),
        n_sig_primary=int(sa.sum()), n_sig_other=int(so.sum()), n_sig_both=int((sa & so).sum())))
for tag in ["decontX_batch_min10_mc5", "decontX_contam_min10_mc5", "decontX_ambient_min10_mc5", "counts_base_min10_mc5", "decontX_base_min10_mc10"]:
    for k in ["microglia", "BAM", "interaction"]:
        f = DE / tag / f"DE_{k}.tsv"
        if f.exists(): comp(tag, k, rd(f))
for k in ["microglia", "BAM"]:
    f = DE / "deseq2_decontX_min10_mc5" / f"DESeq2_{k}.tsv"
    if f.exists(): comp("DESeq2", k, rd(f), "log2FC", "FDR")
    f = DE / "mast_paper" / f"MAST_{k}_hippocampus.tsv"
    if f.exists():
        m = rd(f); m["FDR_paper"] = np.where(m.paper_sig, 0, 1); comp("MAST_paper_settings(sig=paper thresholds)", k, m, "log2FC", "FDR_paper")
ag = pd.DataFrame(rows).round(3); ag.to_csv(TAB / "02_method_agreement.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); print(ag.to_string(index=False))
for k in prim:
    b = pd.read_csv(TAB / f"DE_{k}.tsv", sep="\t")
    print(k, "FDR<0.1:", (b.FDR < 0.1).sum(), "| of those, LODO sign-stable in all runs:",
          ((b.FDR < 0.1) & (b.get("lodo_sign_stability", 1) == 1)).sum())

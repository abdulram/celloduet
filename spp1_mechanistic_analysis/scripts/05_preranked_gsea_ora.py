"""Preranked GSEA (primary; gseapy, gene-set permutation) and ORA (secondary) for global collections and
frozen hypothesis modules. Ranking = DESeq2 Wald statistic (positive = higher in Spp1-siRNA).
Two universes: all tested genes; microglia-intrinsic genes only (carry-over sensitivity)."""
import os, sys, warnings
import numpy as np, pandas as pd, gseapy as gp
from scipy.stats import hypergeom
from statsmodels.stats.multitest import multipletests
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *
warnings.filterwarnings("ignore")

de = pd.read_csv(P("results/differential_expression/complete_differential_expression.tsv"), sep="\t")
de = de[de.stat.notna()].copy()
sym = dict(zip(de.gene_id, de.gene_name.fillna(de.gene_id)))
universes = {"all": de, "intrinsic": de[de.microglia_intrinsic == True]}


def read_gmt(f):
    out = {}
    for l in open(f):
        p = l.rstrip("\n").split("\t"); out[p[0]] = (p[1], p[2:])
    return out


colls = {"GO_BP": "GO_BP_mouse_ensembl.gmt", "GO_MF": "GO_MF_mouse_ensembl.gmt", "GO_CC": "GO_CC_mouse_ensembl.gmt",
         "Hallmark_v7.0": "Hallmark_v7.0_mouse_ensembl.gmt", "WikiPathways_mouse": "WikiPathways_mouse_ensembl.gmt"}
G = {k: read_gmt(P("gene_sets/global", v)) for k, v in colls.items()}
hyp = load_sets()
G["HYPOTHESIS_FROZEN"] = {m: ("frozen", g) for m, g in hyp.items()}


def run_prerank(rnk, sets, minsize, maxsize, tag):
    res = gp.prerank(rnk=rnk, gene_sets={k: v[1] for k, v in sets.items()}, min_size=minsize, max_size=maxsize,
                     permutation_num=2000, seed=SEED, threads=4, outdir=None, verbose=False, no_plot=True)
    r = res.res2d.copy()
    r = r.rename(columns={"Term": "pathway", "NES": "NES", "NOM p-val": "pval", "FDR q-val": "fdr_gseapy", "Lead_genes": "lead"})
    r["NES"] = r.NES.astype(float); r["pval"] = r.pval.astype(float); r["ES"] = r.ES.astype(float)
    # BH within collection on nominal p (reported alongside gseapy's permutation FDR)
    r["fdr_BH"] = multipletests(r.pval.clip(lower=1 / 2001), method="fdr_bh")[1]
    r["leading_edge_symbols"] = r.lead.apply(lambda s: ";".join(sym.get(x, x) for x in str(s).split(";") if x))
    r["n_leading_edge"] = r.lead.apply(lambda s: len([x for x in str(s).split(";") if x]))
    return r[["pathway", "ES", "NES", "pval", "fdr_gseapy", "fdr_BH", "Tag %", "n_leading_edge", "leading_edge_symbols"]]


rows = []
for uname, d in universes.items():
    rnk = d.set_index("gene_id").stat.sort_values(ascending=False)
    U = set(rnk.index)
    for cname, sets in G.items():
        mn, mx = (3, 1000) if cname == "HYPOTHESIS_FROZEN" else (15, 500)
        r = run_prerank(rnk, sets, mn, mx, cname)
        r["database"] = cname; r["universe"] = uname
        r["description"] = r.pathway.map(lambda p: sets[p][0])
        r["n_defined"] = r.pathway.map(lambda p: len(sets[p][1]))
        r["n_in_universe"] = r.pathway.map(lambda p: len(set(sets[p][1]) & U))
        r["coverage"] = r.n_in_universe / r.n_defined
        r["direction"] = np.where(r.NES > 0, "up_in_Spp1siRNA", "down_in_Spp1siRNA")
        rows.append(r)
        print(uname, cname, len(r), "FDR<0.05:", (r.fdr_gseapy < 0.05).sum(), flush=True)
gsea = pd.concat(rows)
gsea.to_csv(P("results/global_enrichment/preranked_gsea_all_collections_both_universes.tsv"), sep="\t", index=False)

# ---- ORA (secondary): FDR<0.05 up / down lists; exploratory nominal p<0.01 microglia-intrinsic lists
lists = {"up_FDR05": de[(de.padj < 0.05) & (de.log2FC > 0)].gene_id, "down_FDR05": de[(de.padj < 0.05) & (de.log2FC < 0)].gene_id,
         "up_p01_intrinsic": de[(de.pvalue < 0.01) & (de.log2FC > 0) & (de.microglia_intrinsic == True)].gene_id,
         "down_p01_intrinsic": de[(de.pvalue < 0.01) & (de.log2FC < 0) & (de.microglia_intrinsic == True)].gene_id}
orows = []
for ln, genes in lists.items():
    U = set(de.gene_id) if "intrinsic" not in ln else set(de.gene_id[de.microglia_intrinsic == True])
    q = set(genes) & U
    for cname, sets in G.items():
        mn = 3 if cname == "HYPOTHESIS_FROZEN" else 15
        recs = []
        for k, (dsc, g) in sets.items():
            gs = set(g) & U
            if len(gs) < mn:
                continue
            k_ov = len(gs & q)
            p = hypergeom.sf(k_ov - 1, len(U), len(gs), len(q)) if k_ov > 0 else 1.0
            recs.append(dict(list=ln, list_size=len(q), universe_size=len(U), database=cname, pathway=k, description=dsc,
                             set_size=len(gs), overlap=k_ov, expected=len(gs) * len(q) / len(U), pval=p,
                             overlap_genes=";".join(sorted(sym.get(x, x) for x in gs & q))))
        r = pd.DataFrame(recs); r["fdr_BH"] = multipletests(r.pval, method="fdr_bh")[1]
        orows.append(r)
ora = pd.concat(orows)
ora.to_csv(P("results/global_enrichment/ORA_up_down_all_collections.tsv"), sep="\t", index=False)
print(ora[ora.fdr_BH < 0.05].groupby(["list", "database"]).size())

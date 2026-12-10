"""Phase 5d: niche communication around microglia and BAMs (LIANA+ 2.1.2, 'consensus' resource, human).
(1) Baseline: li.mt.rank_aggregate on a combined object (myeloid_clean decontX microglia/BAM + global non-myeloid types, raw counts;
    max 2000 nuclei per cell type, sampled evenly across donors), restricted to interactions with microglia or BAM as source or target.
(2) Differential: li.mt.df_to_lr with both-region AD vs NCI pseudobulk DE (moderated t, P, FDR) per cell type
    (myeloid: results/tables/DE_*_bothregions.tsv; others: results/tables/de_global/DE_*_bothregions.tsv).
    interaction_t = mean(ligand_t, receptor_t). A pair is called 'changed' when ligand and receptor move in the same direction
    with P < 0.05 on both sides; this is a descriptive screen (no multiplicity control across pairs), labelled as such.
Outputs results/tables/05_liana_baseline.tsv, 05_liana_differential.tsv, 05_liana_receiver_comparison.tsv."""
import pathlib, numpy as np, pandas as pd, anndata as ad, scanpy as sc, liana as li
root = pathlib.Path(__file__).resolve().parents[1]; tab = root / "results/tables"; rng = np.random.default_rng(7)
MAXN = 2000
my = ad.read_h5ad(root / "data/processed/myeloid_clean.h5ad"); my = my[my.obs.celltype.isin(["microglia", "BAM"])].copy()
my.X = my.layers["decontX"].copy()
gl = ad.read_h5ad(root / "data/processed/all_qc_clustered.h5ad")
import json
cfg = json.load(open(root / "scripts/config/global_celltype_calls.json"))
lab = {str(c): ct for ct, cl in cfg.items() if isinstance(cl, list) and ct != "immune_handled_in_phase1" for c in cl}
gl.obs["celltype"] = gl.obs.leiden.astype(str).map(lab)
cc = json.load(open(root / "scripts/config/cluster_calls.json"))
dbl = gl.obs.predicted_doublet.astype(bool).values | (gl.obs.gsm.isin(cc["scrublet_failed_libraries"]).values & (gl.obs.doublet_score.values > 0.148))
gl = gl[gl.obs.celltype.notna().values & ~dbl]
def sample(obs):
    keep = []
    for ct, s in obs.groupby("celltype", observed=True):
        if len(s) <= MAXN: keep += list(s.index); continue
        per = s.groupby("donor", observed=True).size(); q = int(np.ceil(MAXN / len(per)))
        keep += [i for d, g in s.groupby("donor", observed=True) for i in rng.choice(g.index, min(q, len(g)), replace=False)]
    return keep
gl = gl[sample(gl.obs)].copy(); gl.X = gl.layers["counts"].copy()
cols = ["gsm", "donor", "region", "diagnosis", "celltype"]
A = ad.concat([ad.AnnData(my.X, obs=my.obs[cols].astype(str), var=pd.DataFrame(index=my.var_names)),
               ad.AnnData(gl.X, obs=gl.obs[cols].astype(str), var=pd.DataFrame(index=gl.var_names))], join="inner")
A.layers["counts"] = A.X.copy(); sc.pp.normalize_total(A, target_sum=1e4); sc.pp.log1p(A)
print(A, A.obs.celltype.value_counts().to_dict())
types = sorted(A.obs.celltype.unique())
li.mt.rank_aggregate(A, groupby="celltype", resource_name="consensus", expr_prop=0.1, use_raw=False, n_perms=1000, seed=7, verbose=False)
B = A.uns["liana_res"]; B = B[B.source.isin(["microglia", "BAM"]) | B.target.isin(["microglia", "BAM"])]
B.to_csv(tab / "05_liana_baseline.tsv", sep="\t", index=False)
# differential
dfs = []
for ct in types:
    f = tab / (f"DE_{ct}_bothregions.tsv" if ct in ("microglia", "BAM") else f"de_global/DE_{ct}_bothregions.tsv")
    d = pd.read_csv(f, sep="\t").drop_duplicates("gene").set_index("gene")[["logFC", "t", "P", "FDR"]]
    d = d.reindex(A.var_names); d["celltype"] = ct; dfs.append(d)
D = pd.concat(dfs)
R = li.mt.df_to_lr(A, dea_df=D, groupby="celltype", stat_keys=["logFC", "t", "P", "FDR"], resource_name="consensus", expr_prop=0.1, use_raw=False)
R = R[R.source.isin(["microglia", "BAM"]) | R.target.isin(["microglia", "BAM"])].copy()
R["changed"] = (np.sign(R.ligand_t) == np.sign(R.receptor_t)) & (R.ligand_P < 0.05) & (R.receptor_P < 0.05)
R = R.merge(B[["source", "target", "ligand_complex", "receptor_complex", "magnitude_rank", "specificity_rank"]], on=["source", "target", "ligand_complex", "receptor_complex"], how="left")
R.sort_values("interaction_t").to_csv(tab / "05_liana_differential.tsv", sep="\t", index=False)
# receiver comparison: same source + ligand + receptor, target microglia vs BAM
key = ["source", "ligand_complex", "receptor_complex"]
mg = R[R.target == "microglia"].set_index(key); bm = R[R.target == "BAM"].set_index(key)
C = mg[["ligand_t", "receptor_t", "receptor_P", "interaction_t", "changed"]].join(bm[["receptor_t", "receptor_P", "interaction_t", "changed"]], lsuffix="_mg", rsuffix="_bam", how="inner")
# receptor-side interaction statistic from the celltype x diagnosis model
it = pd.read_csv(tab / "DE_interaction_bothregions.tsv", sep="\t").drop_duplicates("gene").set_index("gene")
C["receptor_interaction_t"] = [it.t.get(r.split("_")[0], np.nan) for r in C.index.get_level_values("receptor_complex")]
C["receptor_interaction_FDR"] = [it.FDR.get(r.split("_")[0], np.nan) for r in C.index.get_level_values("receptor_complex")]
C.reset_index().to_csv(tab / "05_liana_receiver_comparison.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(R.groupby(["source", "target"]).changed.sum().unstack().fillna(0).astype(int))
print(R[R.changed].sort_values("interaction_t")[["source", "target", "ligand_complex", "receptor_complex", "ligand_t", "receptor_t", "interaction_t", "specificity_rank"]].head(40).round(3).to_string())

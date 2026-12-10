"""Phase 5a: donor x region pseudobulk (raw counts) for non-myeloid cell types, from global clusters
(scripts/config/global_celltype_calls.json). Scrublet doublets removed (with the Phase 1 median-threshold fallback for the 3 failed libraries).
Output: data/processed/pseudobulk_global/pb_counts.tsv.gz, pb_coldata.tsv; results/tables/05_global_nuclei_per_sample.tsv."""
import json, pathlib
import numpy as np, pandas as pd, anndata as ad
root = pathlib.Path(__file__).resolve().parents[1]
cfg = json.load(open(root / "scripts/config/global_celltype_calls.json"))
cc = json.load(open(root / "scripts/config/cluster_calls.json"))
out = root / "data/processed/pseudobulk_global"; out.mkdir(parents=True, exist_ok=True)
a = ad.read_h5ad(root / "data/processed/all_qc_clustered.h5ad")
lab = {str(c): ct for ct, cl in cfg.items() if isinstance(cl, list) and ct != "immune_handled_in_phase1" for c in cl}
a.obs["celltype"] = a.obs.leiden.astype(str).map(lab)
# Phase 1 fallback: median auto-threshold of the other 22 libraries = 0.148 (notes/decisions.md)
f = a.obs.gsm.isin(cc["scrublet_failed_libraries"]).values
dbl = a.obs.predicted_doublet.astype(bool).values | (f & (a.obs.doublet_score.values > 0.148))
keep = a.obs.celltype.notna().values & ~dbl
a = a[keep]; print("kept", a.n_obs, a.obs.celltype.value_counts().to_dict())
X = a.layers["counts"]; cols, rows = [], []
for (gsm, ct), s in a.obs.groupby(["gsm", "celltype"], observed=True):
    idx = a.obs_names.get_indexer(s.index); cols.append(np.asarray(X[idx].sum(0)).ravel())
    r = s.iloc[0]; rows.append(dict(sample=f"{gsm}|{ct}", gsm=gsm, celltype=ct, donor=r.donor, region=r.region, diagnosis=r.diagnosis, n_nuclei=len(s)))
cd = pd.DataFrame(rows)
meta = pd.read_csv(root / "data/processed/donor_metadata.tsv", sep="\t")[["donor", "age", "sex", "pmi_h", "apoe"]]
cd = cd.merge(meta, on="donor", how="left")
pd.DataFrame(np.vstack(cols).T.astype(np.int64), index=a.var_names, columns=cd["sample"]).to_csv(out / "pb_counts.tsv.gz", sep="\t")
cd.to_csv(out / "pb_coldata.tsv", sep="\t", index=False)
cd.pivot_table(index=["donor", "region"], columns="celltype", values="n_nuclei", fill_value=0).to_csv(root / "results/tables/05_global_nuclei_per_sample.tsv", sep="\t")
print(cd.groupby(["celltype", "region"]).agg(n=("sample", "size"), ge10=("n_nuclei", lambda x: (x >= 10).sum()), med=("n_nuclei", "median")))

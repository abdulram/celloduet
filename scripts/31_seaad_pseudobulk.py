"""Phase 7a: SEA-AD MTG pseudobulk (donor x cell type) from the streamed immune subsets (data/raw/seaad/immune/*.h5ad, X = UMIs).
Cell-type mapping and inclusion: see notes/decisions.md (Micro-PVM_1 = BAM; Micro-PVM_2/_2_1/_2_3/_3 = microglia; 'Used in analysis' only).
Outputs data/processed/seaad/pb_counts.tsv.gz, pb_coldata.tsv, and results/tables/07_seaad_inventory.tsv."""
import glob, pathlib
import numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp
root = pathlib.Path(__file__).resolve().parents[1]; out = root / "data/processed/seaad"; out.mkdir(parents=True, exist_ok=True)
MAP = {"Micro-PVM_1": "BAM", "Micro-PVM_2": "microglia", "Micro-PVM_2_1-SEAAD": "microglia", "Micro-PVM_2_3-SEAAD": "microglia", "Micro-PVM_3-SEAAD": "microglia"}
META = ["Donor ID", "Sex", "Age at Death", "PMI", "Brain pH", "RIN", "Overall AD neuropathological Change", "Thal", "Braak", "CERAD score",
        "Overall CAA Score", "Highest Lewy Body Disease", "LATE", "Cognitive Status", "APOE Genotype", "Severely Affected Donor", "Neurotypical reference"]
cols, cnt, rows = [], [], []
var = None
for f in sorted(glob.glob(str(root / "data/raw/seaad/immune/*.h5ad"))):
    a = ad.read_h5ad(f)
    var = a.var_names if var is None else var
    assert (a.var_names == var).all()
    u = a.obs["Used in analysis"].astype(str).isin(["True", "1", "true"])
    a = a[u.values & a.obs["Supertype"].astype(str).isin(MAP).values]
    a.obs["celltype"] = a.obs["Supertype"].astype(str).map(MAP)
    for (ct, meth), s in a.obs.groupby(["celltype", a.obs["method"].astype(str)], observed=True):
        X = a[s.index].X
        cnt.append(np.asarray(X.sum(0)).ravel())
        m = s.iloc[0][META].to_dict(); m.update(celltype=ct, method=meth, n_nuclei=len(s), sample=f"{m['Donor ID']}|{ct}|{meth}",
                                               median_umi=float(np.median(np.asarray(X.sum(1)).ravel())))
        rows.append(m)
cd = pd.DataFrame(rows)
pb = pd.DataFrame(np.vstack(cnt).T.astype(np.int64), index=var, columns=cd["sample"])
pb.to_csv(out / "pb_counts.tsv.gz", sep="\t"); cd.to_csv(out / "pb_coldata.tsv", sep="\t", index=False)
inv = cd.pivot_table(index=["Overall AD neuropathological Change", "Cognitive Status"], columns="celltype", values="n_nuclei",
                     aggfunc=[len, "median", lambda x: (x >= 10).sum()])
inv.to_csv(root / "results/tables/07_seaad_inventory.tsv", sep="\t"); print(inv); print(cd.method.value_counts())

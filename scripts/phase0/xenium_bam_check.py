"""Independent BAM identity check for Xenium outputs (cell_feature_matrix.h5[.gz] + cells.parquet[.gz]).
Usage: python3 -I xenium_bam_check.py <cell_feature_matrix.h5[.gz]> <cells.parquet[.gz]>"""
import sys, gzip, shutil, os, h5py, numpy as np, pandas as pd, scipy.sparse as sp
from scipy.spatial import cKDTree
h5, pq = sys.argv[1], sys.argv[2]
if h5.endswith(".gz"):
    out = h5[:-3]
    if not os.path.exists(out):
        with gzip.open(h5) as a, open(out, "wb") as b: shutil.copyfileobj(a, b)
    h5 = out
f = h5py.File(h5, "r")["matrix"]
X = sp.csc_matrix((f["data"][:], f["indices"][:], f["indptr"][:]), shape=f["shape"][:]).T.tocsr()
genes = np.array([g.decode() for g in f["features"]["name"][:]]); bc = np.array([b.decode() for b in f["barcodes"][:]])
import io
c = pd.read_parquet(io.BytesIO(gzip.open(pq).read()) if pq.endswith(".gz") else pq).set_index("cell_id").loc[bc]
gi = {g.upper(): i for i, g in enumerate(genes)}
det = lambda g: (X[:, gi[g]] > 0).toarray().ravel() if g in gi else None
bam = [g for g in ["MRC1","CD163","F13A1","LYVE1","SIGLEC1","MS4A7","PF4","FOLR2"] if g in gi]
mg = [g for g in ["P2RY12","TMEM119","CX3CR1","SALL1"] if g in gi]
endo = [g for g in ["CLDN5","PECAM1","FLT1","ESAM"] if g in gi]
print(f"cells={X.shape[0]} genes={X.shape[1]} BAM genes on panel={bam} microglia={mg} endo={endo} SPP1 on panel={'SPP1' in gi}")
a, b = det("MRC1"), det("CD163")
print(f"MRC1-CD163 obs/exp={(a&b).mean()/(a.mean()*b.mean()):.1f} n={(a&b).sum()} | control MRC1-SNAP25 obs/exp={(a&det('SNAP25')).mean()/(a.mean()*det('SNAP25').mean()):.2f}" if 'SNAP25' in gi else "")
nb = sum(det(g) for g in bam); nm = sum(det(g) for g in mg) if mg else np.zeros(len(nb))
call = (nb >= 3) & (nm == 0)
E = np.asarray(X[:, [gi[g] for g in endo]].sum(1)).ravel() >= 3
xy = c[["x_centroid", "y_centroid"]].values; t = cKDTree(xy[E])
d, _ = t.query(xy, k=2)
dist = np.where(E, d[:, 1], d[:, 0])
micro = (nm >= 2) & (nb == 0)
print(f"BAM call (>=3 BAM, 0 microglial): {call.sum()} | median dist to endothelial cell: BAM {np.median(dist[call]):.1f} um vs microglia {np.median(dist[micro]):.1f} um (n micro={micro.sum()}) | frac BAM <=15um {np.mean(dist[call]<=15):.2f} vs micro {np.mean(dist[micro]<=15):.2f}")
if "SPP1" in gi: print(f"SPP1+ in BAM calls {det('SPP1')[call].mean():.2f}")
for g in ["CD44","ITGAV","ITGB1","ITGB5"]:
    if g in gi: print(f"  {g} in BAM calls {det(g)[call].mean():.2f}")

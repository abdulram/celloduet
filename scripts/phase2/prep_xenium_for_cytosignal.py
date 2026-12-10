"""Prepare a Xenium section for CytoSignal radius tuning (checker v2 §4-§5, decision D16).

- Gene Expression features only; mouse symbols are mapped to human through the strict 1:1 MGI table
  (resources/orthologs_mgi/mouse_human_1to1.csv); genes without a 1:1 ortholog are dropped and counted.
  For a human section pass "none" as the ortholog table.
- Cell-type calls (v2 §4) are made on the ORIGINAL symbols, before mapping:
    BAM        >= 3 of {Mrc1,Cd163,F13a1,Lyve1,Siglec1,Ms4a7,Folr2} detected and 0 of {Tmem119,Cx3cr1,Sall1}
    microglia  >= 2 of {Tmem119,Cx3cr1,Sall1} and 0 BAM markers
    endothelial >= 3 summed counts over {Pecam1,Flt1,Esam}
    mural      >= 2 of {Kcnj8,Vtn,Abcc9,Notch3,Cspg4,Des,Myh11} detected and not endothelial (Pdgfrb excluded)
  (mouse panel; markers absent from a panel are skipped and listed in prep.log)
- Writes real coordinates (um) and one coordinate-scrambled copy: coordinates permuted across cells
  with numpy default_rng(seed).

Usage: python3 -I prep_xenium_for_cytosignal.py <cell_feature_matrix.h5[.gz]> <cells.parquet[.gz]> <orthologs.csv|none> <out_dir> [scramble_seed=1]
Outputs in out_dir: counts.mtx (genes x cells), genes.txt, barcodes.txt, loc.csv, loc_scrambled.csv, celltypes.csv, prep.log
"""
import sys, os, gzip, io, shutil, hashlib, h5py, numpy as np, pandas as pd, scipy.sparse as sp, scipy.io as sio

h5, pq, orth, out = sys.argv[1:5]
seed = int(sys.argv[5]) if len(sys.argv) > 5 else 1
os.makedirs(out, exist_ok=True)
logl = []
def log(*a):
    m = " ".join(str(x) for x in a); print(m); logl.append(m)

if h5.endswith(".gz"):
    tmp = os.path.join(out, "_tmp.h5")
    with gzip.open(h5) as a, open(tmp, "wb") as b: shutil.copyfileobj(a, b)
    h5 = tmp
f = h5py.File(h5, "r")["matrix"]
X = sp.csc_matrix((f["data"][:], f["indices"][:], f["indptr"][:]), shape=f["shape"][:])  # features x cells
names = np.array([g.decode() for g in f["features"]["name"][:]])
ftype = np.array([t.decode() for t in f["features"]["feature_type"][:]])
bc = np.array([b.decode() for b in f["barcodes"][:]])
ge = ftype == "Gene Expression"
X = X[ge].tocsr(); names = names[ge]
log(f"input {os.path.basename(sys.argv[1])}: cells {X.shape[1]}, gene features {X.shape[0]}")
c = pd.read_parquet(io.BytesIO(gzip.open(pq).read()) if pq.endswith(".gz") else pq).set_index("cell_id")
c.index = c.index.astype(str)
c = c.loc[bc]

gi = {g: i for i, g in enumerate(names)}
def det(gs):
    gs = [g for g in gs if g in gi]
    return gs, (X[[gi[g] for g in gs]] > 0).toarray() if gs else np.zeros((0, X.shape[1]), bool)
bam_g, B = det(["Mrc1", "Cd163", "F13a1", "Lyve1", "Siglec1", "Ms4a7", "Folr2"])
mg_g, M = det(["Tmem119", "Cx3cr1", "Sall1"])
end_g = [g for g in ["Pecam1", "Flt1", "Esam"] if g in gi]
mur_g, R = det(["Kcnj8", "Vtn", "Abcc9", "Notch3", "Cspg4", "Des", "Myh11"])
log("markers on panel: BAM", bam_g, "| microglia", mg_g, "| endothelial", end_g, "| mural", mur_g)
nb, nm, nr = B.sum(0), M.sum(0), R.sum(0)
E = np.asarray(X[[gi[g] for g in end_g]].sum(0)).ravel() >= 3
ct = np.full(X.shape[1], "other", dtype=object)
ct[(nr >= 2) & ~E] = "mural"
ct[E] = "endothelial"
ct[(nm >= 2) & (nb == 0)] = "microglia"
ct[(nb >= 3) & (nm == 0)] = "BAM"
# a cell can satisfy several rules; report overlaps rather than hide them
log("overlaps: BAM&endo", int(((nb >= 3) & (nm == 0) & E).sum()), "| microglia&endo", int(((nm >= 2) & (nb == 0) & E).sum()),
    "| mural&BAM", int(((nr >= 2) & ~E & (nb >= 3) & (nm == 0)).sum()), "(precedence BAM > microglia > endothelial > mural)")
log("cell types:", pd.Series(ct).value_counts().to_dict())

if orth != "none":
    t = pd.read_csv(orth); m2h = dict(zip(t["mouse"], t["human"]))
    keep = np.array([g in m2h for g in names])
    log(f"1:1 ortholog mapping: kept {keep.sum()} of {len(names)} genes; dropped {(~keep).sum()}")
    X = X[keep]; names = np.array([m2h[g] for g in names[keep]])
assert len(set(names)) == len(names)

xy = c[["x_centroid", "y_centroid"]].to_numpy()
rng = np.random.default_rng(seed)
xy_s = xy[rng.permutation(len(xy))]
sio.mmwrite(os.path.join(out, "counts.mtx"), X.tocoo())
open(os.path.join(out, "genes.txt"), "w").write("\n".join(names) + "\n")
open(os.path.join(out, "barcodes.txt"), "w").write("\n".join(bc) + "\n")
pd.DataFrame(xy, index=bc, columns=["x", "y"]).to_csv(os.path.join(out, "loc.csv"), index_label="cell")
pd.DataFrame(xy_s, index=bc, columns=["x", "y"]).to_csv(os.path.join(out, "loc_scrambled.csv"), index_label="cell")
pd.DataFrame({"cell": bc, "celltype": ct}).to_csv(os.path.join(out, "celltypes.csv"), index=False)
log(f"scramble seed {seed}; orthologs {orth}" + (f" sha256 {hashlib.sha256(open(orth,'rb').read()).hexdigest()}" if orth != "none" else ""))
open(os.path.join(out, "prep.log"), "w").write("\n".join(logl) + "\n")
if h5.endswith("_tmp.h5"): os.remove(h5)

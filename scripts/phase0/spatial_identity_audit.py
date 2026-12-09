"""Phase 0 audit: can candidate spatial datasets identify BAMs at all?

For each dataset, report the detection rate of BAM markers (MRC1, CD163, F13A1, LYVE1,
SIGLEC1, MS4A7, FOLR2) and microglial markers, and count units (cells or bins) carrying
>= 2 BAM markers. Results are logged as F7, F8 and F10 in docs/decision_log.md.

Usage:
  python3 -I spatial_identity_audit.py stereo  <file.cellbin.gef>
  python3 -I spatial_identity_audit.py visiumhd <prefix>   # expects <prefix>_{matrix.mtx,features.tsv,barcodes.tsv}.gz
  python3 -I spatial_identity_audit.py starmap <expression_matrix_raw.csv> <metadata.csv>
  python3 -I spatial_identity_audit.py h5ad <file.h5ad>
"""
import sys
import numpy as np, pandas as pd, scipy.sparse as sp

BAM = ["MRC1", "LYVE1", "CD163", "F13A1", "SIGLEC1", "MS4A7", "FOLR2"]
MG = ["P2RY12", "TMEM119", "CX3CR1", "CSF1R"]
OTHER = ["SPP1", "CD44", "ITGAV", "ITGB5", "PTPRC", "CLDN5", "PDGFRB"]


def report(X, genes, label):
    gi = {g.upper(): i for i, g in enumerate(genes)}
    tot = np.asarray(X.sum(1)).ravel()
    print(f"== {label}: units={X.shape[0]} median UMI={np.median(tot):.0f}")
    for g in BAM + MG + OTHER:
        if g in gi:
            print(f"  {g:8s} frac>0={(X[:, gi[g]] > 0).mean():.4f}")
        else:
            print(f"  {g:8s} NOT ON PANEL")
    b = [gi[g] for g in BAM if g in gi]
    m = [gi[g] for g in MG if g in gi]
    nb = np.asarray((X[:, b] > 0).sum(1)).ravel()
    nm = np.asarray((X[:, m] > 0).sum(1)).ravel() if m else np.zeros_like(nb)
    print(f"  units >=2 BAM markers: {(nb >= 2).sum()}  | >=2 BAM & 0 microglial: {((nb >= 2) & (nm == 0)).sum()}")


def stereo(path):
    import h5py
    f = h5py.File(path, "r")["cellBin"]
    cell, exp = f["cell"][:], f["cellExp"][:]
    genes = [g.decode() for g in f["gene"]["geneName"][:]]
    rows = np.repeat(np.arange(len(cell)), cell["geneCount"].astype(np.int64))
    X = sp.csr_matrix((exp["count"].astype(np.float32), (rows, exp["geneID"].astype(np.int64))), shape=(len(cell), len(genes)))
    report(X, genes, f"Stereo-seq cellbin {path}")


def visiumhd(prefix):
    import scipy.io as sio
    M = sio.mmread(f"{prefix}_matrix.mtx.gz").tocsc()
    genes = pd.read_csv(f"{prefix}_features.tsv.gz", sep="\t", header=None)[1].values
    bc = pd.read_csv(f"{prefix}_barcodes.tsv.gz", header=None)[0].str.extract(r"s_002um_(\d+)_(\d+)").astype(int).values
    for size in (4, 8):  # 8 um and 16 um
        key = (bc[:, 0] // size) * 100000 + (bc[:, 1] // size)
        u, inv = np.unique(key, return_inverse=True)
        A = sp.csr_matrix((np.ones(len(inv)), (np.arange(len(inv)), inv)), shape=(len(inv), len(u)))
        Y = (M @ A).T.tocsr()
        Y = Y[np.asarray(Y.sum(1)).ravel() >= 20]
        report(Y, genes, f"Visium HD {prefix}, {size * 2} um bins (>=20 UMI)")


def starmap(expr, meta):
    X = pd.read_csv(expr, index_col=0).T
    report(sp.csr_matrix(X.values), [g.upper() for g in X.columns], f"STARmap PLUS {expr}")


def h5ad(path):
    import anndata as ad
    a = ad.read_h5ad(path)
    X = a.X if sp.issparse(a.X) else sp.csr_matrix(a.X)
    report(sp.csr_matrix(X), list(a.var_names.astype(str)), f"h5ad {path}")


if __name__ == "__main__":
    {"stereo": stereo, "visiumhd": visiumhd, "starmap": starmap, "h5ad": h5ad}[sys.argv[1]](*sys.argv[2:])

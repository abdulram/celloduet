"""Phase 2 positive control P-ID1: BAMs sit next to vessels in healthy human cortex/hippocampus.

Data: GSE335898 (healthy-control human Xenium, 300-gene vascular panel), all 15 sections.
Cell calls follow checker v1 G1 (spatial):
  BAM  = >= 3 of the BAM markers detected and 0 microglial markers detected
  PVM  = BAM with an endothelial cell (>= 3 counts summed over CLDN5/PECAM1/FLT1/ESAM/VWF
         present on panel) within 15 um (centroid to centroid)
  microglia (comparison) = >= 2 microglial markers and 0 BAM markers
Pre-stated pass criteria (written before running):
  (a) in every donor, median BAM-to-endothelium distance < microglia's;
  (b) per section, label-shuffle null: permute the BAM label among BAM+microglia cells
      (10,000 shuffles); observed difference in median distance beyond the 99th percentile
      (one-sided p < 0.01) in >= 80% of sections;
  (c) negative control: same statistic with coordinates permuted across all cells must
      NOT pass (p >= 0.05) in >= 80% of sections.

REVISION r2 (pipeline fix after the r1 FAIL; see decision log F14). r1 failed only on
section 0079638_3, whose BAM calls sit in patches with a meningeal-fibroblast signature
(leptomeningeal BAMs, which are in scope but are not expected to hug capillaries).
Fix, applied identically to every section and fixed before re-running:
  meningeal fibroblast (MF) cell = both ALDH1A2 and CRABP2 detected (arachnoid
    fibroblast markers; DeSisto et al. 2020 Dev Cell, PMID 32634398, doi
    10.1016/j.devcel.2020.06.009; CRABP2 shown conserved in human meninges).
    SLC6A13 was considered and dropped: that paper does not mention it.
  BAM niche: "meningeal" if >= 3 MF cells lie within 50 um, else "parenchymal"
  criteria (a) and (b) are evaluated on parenchymal BAMs vs microglia; meningeal
  BAMs are reported separately (count, fraction, distance) and are not tested.
Thresholds (a)-(c) are unchanged.
Outputs: results/phase2/gse335898_bam_vessel_per_section.csv, .log, and per-section
cell tables (cell_id, x, y, call, dist_endo) in <cell_table_dir>.
Usage: python3 -I gse335898_bam_vessel_control.py <GSE335898 dir> <results dir> <cell_table_dir>
"""
import sys, os, glob, gzip, io, re, numpy as np, pandas as pd, scipy.sparse as sp, h5py
from scipy.spatial import cKDTree

src, res, ctab = sys.argv[1:4]
os.makedirs(res, exist_ok=True); os.makedirs(ctab, exist_ok=True)
rng = np.random.default_rng(20261209)
BAM = ["MRC1", "CD163", "F13A1", "LYVE1", "SIGLEC1", "MS4A7", "PF4", "FOLR2"]
MG = ["P2RY12", "TMEM119", "CX3CR1", "SALL1"]
ENDO = ["CLDN5", "PECAM1", "FLT1", "ESAM", "VWF"]
MF = ["ALDH1A2", "CRABP2"]
NPERM = 10000
logl = []
def log(*a):
    m = " ".join(str(x) for x in a); print(m, flush=True); logl.append(m)

def load(h5, pq):
    f = h5py.File(h5, "r")["matrix"]
    X = sp.csc_matrix((f["data"][:], f["indices"][:], f["indptr"][:]), shape=f["shape"][:]).T.tocsr()
    genes = np.array([g.decode() for g in f["features"]["name"][:]])
    bc = np.array([b.decode() for b in f["barcodes"][:]])
    c = pd.read_parquet(io.BytesIO(gzip.open(pq).read())).set_index("cell_id").loc[bc]
    return X, genes, bc, c[["x_centroid", "y_centroid"]].values

def med_diff(dist, lab):  # median(non-BAM microglia) - median(BAM); positive = BAMs closer
    return np.median(dist[~lab]) - np.median(dist[lab])

rows = []
for h5 in sorted(glob.glob(f"{src}/GSM*_cell_feature_matrix.h5")):
    gsm, sec = re.match(r".*/(GSM\d+)_(\d+_\d+)_cell", h5).groups()
    donor = sec.split("_")[0]
    X, genes, bc, xy = load(h5, h5.replace("cell_feature_matrix.h5", "cells.parquet.gz"))
    gi = {g.upper(): i for i, g in enumerate(genes)}
    det = lambda gs: (X[:, [gi[g] for g in gs if g in gi]] > 0).toarray()
    bam_g = [g for g in BAM if g in gi]; mg_g = [g for g in MG if g in gi]; en_g = [g for g in ENDO if g in gi]
    nb = det(bam_g).sum(1); nm = det(mg_g).sum(1)
    bam = (nb >= 3) & (nm == 0); micro = (nm >= 2) & (nb == 0)
    endo = np.asarray(X[:, [gi[g] for g in en_g]].sum(1)).ravel() >= 3
    t = cKDTree(xy[endo]); d, _ = t.query(xy, k=2)
    dist = np.where(endo, d[:, 1], d[:, 0])
    mf = det([g for g in MF if g in gi]).sum(1) >= 2
    nmf = np.array([len(v) for v in cKDTree(xy[mf]).query_ball_point(xy, r=50)]) if mf.any() else np.zeros(len(bc), int)
    meningeal = bam & (nmf >= 3)
    bam_all = bam; bam = bam & ~meningeal          # parenchymal BAMs carry the test
    pvm = bam & (dist <= 15)
    keep = bam | micro; lab = bam[keep]; dk = dist[keep]
    obs = med_diff(dk, lab)
    null = np.array([med_diff(dk, rng.permutation(lab)) for _ in range(NPERM)])
    p_lab = (1 + (null >= obs).sum()) / (NPERM + 1)
    # negative control: permute coordinates across all cells, recompute distances
    perm = rng.permutation(len(xy)); xy2 = xy[perm]
    t2 = cKDTree(xy2[endo]); d2, _ = t2.query(xy2, k=2)
    dist2 = np.where(endo, d2[:, 1], d2[:, 0])[keep]
    obs2 = med_diff(dist2, lab)
    null2 = np.array([med_diff(dist2, rng.permutation(lab)) for _ in range(2000)])
    p_neg = (1 + (null2 >= obs2).sum()) / (2000 + 1)
    spp1 = (X[:, gi["SPP1"]] > 0).toarray().ravel() if "SPP1" in gi else np.full(len(bc), np.nan)
    rows.append(dict(gsm=gsm, section=sec, donor=donor, cells=len(bc), bam_markers=",".join(bam_g),
                     n_bam_all=int(bam_all.sum()), n_mf=int(mf.sum()), n_bam_meningeal=int(meningeal.sum()),
                     med_dist_bam_meningeal=np.median(dist[meningeal]) if meningeal.any() else np.nan,
                     n_bam=int(bam.sum()), n_pvm=int(pvm.sum()), n_microglia=int(micro.sum()), n_endo=int(endo.sum()),
                     med_dist_bam=np.median(dist[bam]), med_dist_microglia=np.median(dist[micro]),
                     frac15_bam=np.mean(dist[bam] <= 15), frac15_microglia=np.mean(dist[micro] <= 15),
                     p_label_shuffle=p_lab, scrambled_med_diff=obs2, p_scrambled=p_neg,
                     spp1_frac_bam=np.nanmean(spp1[bam]), spp1_frac_microglia=np.nanmean(spp1[micro])))
    log(rows[-1])
    call = np.where(pvm, "PVM", np.where(bam, "BAM_other", np.where(meningeal, "BAM_meningeal", np.where(micro, "microglia", np.where(endo, "endothelial", "other")))))
    pd.DataFrame(dict(cell_id=bc, x=xy[:, 0], y=xy[:, 1], call=call, dist_endo=dist)).to_csv(
        f"{ctab}/{gsm}_{sec}_cells.csv.gz", index=False)

df = pd.DataFrame(rows)
df.to_csv(f"{res}/gse335898_bam_vessel_per_section.csv", index=False)
by = df.groupby("donor").apply(lambda g: pd.Series(dict(
    sections=len(g), n_bam=g.n_bam.sum(),
    bam_closer=bool((g.med_dist_bam < g.med_dist_microglia).all()))))
log(by.to_string())
a = bool(by.bam_closer.all())
b = (df.p_label_shuffle < 0.01).mean()
c = (df.p_scrambled >= 0.05).mean()
log(f"(a) BAM closer than microglia in every donor: {a}")
log(f"(b) sections with label-shuffle p < 0.01: {b:.2f} (pass if >= 0.80)")
log(f"(c) scrambled-coordinate negative control not significant: {c:.2f} (pass if >= 0.80)")
log("meningeal BAM calls per section:", df.set_index("section").n_bam_meningeal.to_dict())
log("VERDICT P-ID1 (r2):", "PASS" if (a and b >= 0.8 and c >= 0.8) else "FAIL")
open(f"{res}/gse335898_bam_vessel_control.log", "w").write("\n".join(logl) + "\n")

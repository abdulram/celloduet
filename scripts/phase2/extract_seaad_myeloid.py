"""Extract SEA-AD Multiregion snRNA-seq myeloid data for DISCOVERY donors only.

Per region (raw counts h5ad from the Allen Brain Cell Atlas bucket, release 20260630):
  * Micro-PVM_1 (PVM supertype, CS20260630_SUPR_201) nuclei: full raw-count rows
    -> <out>/pvm_<region>.npz (CSR) + pvm_<region>_obs.csv
  * microglia (Micro-PVM_2..4 supertypes, CS20260630_SUPR_202..206): pseudobulk raw
    counts summed per donor -> <out>/microglia_pb_<region>.npz + _obs.csv
    (used later by gate G7, specificity)
Hold-out rule (D13): donors marked 'holdout' in splits/seaad_donor_split_v2_LOCKED.csv
are dropped from the cell list using metadata donor_label BEFORE any expression row is
read; their expression is never read. Each downloaded h5ad is deleted after extraction.

Usage: python3 -I extract_seaad_myeloid.py <split_csv> <tmp_dir> <out_dir> [regions...]
"""
import sys, os, io, csv, time, hashlib, subprocess, urllib.request
import numpy as np, pandas as pd, scipy.sparse as sp, h5py

split_csv, tmp, out = sys.argv[1:4]
regions = sys.argv[4:] or ["AnG", "FI", "HIP", "LEC", "ITG", "STG", "V1C", "MEC", "MTG", "DFC"]
os.makedirs(tmp, exist_ok=True); os.makedirs(out, exist_ok=True)
S3 = "https://allen-brain-cell-atlas.s3.us-west-2.amazonaws.com/"
MEMB = S3 + "metadata/SEA-AD-Multiregion-taxonomy/20260711/cell_to_cluster_membership.csv"
META = S3 + "metadata/SEA-AD-Multiregion-10X/20260801/cell_metadata.csv"
MAT = S3 + "expression_matrices/SEA-AD-Multiregion-10X/20260630/{r}-10X-raw.h5ad"
PVM = "CS20260630_SUPR_201"
MG = {f"CS20260630_SUPR_{i}" for i in range(202, 207)}
logf = open(os.path.join(out, "extract.log"), "a")
def log(*a):
    m = time.strftime("%F %T ") + " ".join(str(x) for x in a); print(m, flush=True); logf.write(m + "\n"); logf.flush()
def stream(url):
    return io.TextIOWrapper(urllib.request.urlopen(url, timeout=600), encoding="utf-8")

split = pd.read_csv(split_csv)
log("split sha256", hashlib.sha256(open(split_csv, "rb").read()).hexdigest())
disc = set(split.loc[split.set == "discovery", "donor_label"])
log("discovery donors:", len(disc))

lab = {}
for r in csv.DictReader(stream(MEMB)):
    if r["label"] == PVM: lab[r["cell_label"]] = "PVM"
    elif r["label"] in MG: lab[r["cell_label"]] = "microglia"
cells = {}
n_drop = 0
for r in csv.DictReader(stream(META)):
    if r["cell_label"] in lab:
        if r["donor_label"] in disc:
            cells[r["cell_label"]] = (lab[r["cell_label"]], r["donor_label"], r["feature_matrix_label"].replace("-10X", ""),
                                      float(r["umi_count"]))
        else:
            n_drop += 1
log(f"myeloid nuclei kept (discovery): {len(cells)}; dropped (hold-out donors, metadata only): {n_drop}")

def strings(ds):
    if isinstance(ds, h5py.Group):  # categorical
        cats = np.array([x.decode() if isinstance(x, bytes) else x for x in ds["categories"][:]])
        return cats[ds["codes"][:]]
    return np.array([x.decode() if isinstance(x, bytes) else x for x in ds[:]])

for reg in regions:
    if os.path.exists(os.path.join(out, f"pvm_{reg}.npz")):
        log(reg, "already done"); continue
    fn = os.path.join(tmp, f"{reg}-10X-raw.h5ad")
    if not os.path.exists(fn):
        log(reg, "downloading")
        part = fn + ".part"   # download to .part, resume on resets, rename only when complete
        for attempt in range(8):
            r = subprocess.run(["curl", "-s", "-S", "--retry", "4", "-C", "-", "-o", part, MAT.format(r=reg)])
            if r.returncode == 0: break
            log(reg, f"download interrupted (curl {r.returncode}); resuming, attempt {attempt + 2}")
            time.sleep(10 * (attempt + 1))
        else:
            raise SystemExit(f"{reg}: download failed after retries")
        os.rename(part, fn)
    f = h5py.File(fn, "r")
    obs_cells = strings(f["obs"]["cell_label"])
    genes = strings(f["var"]["gene_symbol"])
    if not os.path.exists(os.path.join(out, "genes.csv")):
        pd.DataFrame(dict(gene_symbol=genes, gene_identifier=strings(f["var"]["gene_identifier"]))).to_csv(
            os.path.join(out, "genes.csv"), index=False)
    idx = np.array([i for i, c in enumerate(obs_cells) if c in cells])
    kinds = np.array([cells[obs_cells[i]][0] for i in idx])
    indptr = f["X"]["indptr"][:]
    D, I = f["X"]["data"], f["X"]["indices"]
    def row(i):
        a, b = indptr[i], indptr[i + 1]
        return D[a:b], I[a:b]
    # PVM rows
    pv = idx[kinds == "PVM"]
    data, ind, ptr = [], [], [0]
    for i in pv:
        d, j = row(i); data.append(d); ind.append(j); ptr.append(ptr[-1] + len(d))
    M = sp.csr_matrix((np.concatenate(data) if data else [], np.concatenate(ind) if ind else [], ptr),
                      shape=(len(pv), len(genes)))
    sp.save_npz(os.path.join(out, f"pvm_{reg}.npz"), M)
    pd.DataFrame([(obs_cells[i],) + cells[obs_cells[i]][1:] for i in pv],
                 columns=["cell_label", "donor_label", "region", "umi_count"]).to_csv(
        os.path.join(out, f"pvm_{reg}_obs.csv"), index=False)
    # microglia pseudobulk per donor
    mg = idx[kinds == "microglia"]
    donors = sorted({cells[obs_cells[i]][1] for i in mg})
    di = {d: k for k, d in enumerate(donors)}
    PB = np.zeros((len(donors), len(genes)), dtype=np.float64); n = np.zeros(len(donors), int)
    for i in mg:
        d, j = row(i); k = di[cells[obs_cells[i]][1]]; PB[k, j] += d; n[k] += 1
    sp.save_npz(os.path.join(out, f"microglia_pb_{reg}.npz"), sp.csr_matrix(PB))
    pd.DataFrame(dict(donor_label=donors, region=reg, n_nuclei=n)).to_csv(
        os.path.join(out, f"microglia_pb_{reg}_obs.csv"), index=False)
    f.close(); os.remove(fn)
    log(f"{reg}: PVM nuclei {len(pv)}, microglia nuclei {len(mg)} in {len(donors)} donors; h5ad deleted")
log("done")

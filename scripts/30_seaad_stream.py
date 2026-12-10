#!/usr/bin/env python3
"""Phase 7a: stream SEA-AD MTG per-donor h5ad files (s3://sea-ad-single-cell-profiling, public), keep Subclass == 'Immune'
nuclei (Micro-PVM supertypes + lymphocytes) with raw UMI counts, delete each full file. Usage: 30_seaad_stream.py <s3 key>
Writes data/raw/seaad/immune/<donor>.h5ad and data/raw/seaad/manifest/<donor>.tsv (key, bytes, ETag)."""
import sys, pathlib, urllib.request, anndata as ad, scipy.sparse as sp
ROOT = pathlib.Path(__file__).resolve().parents[1]
key = sys.argv[1]; donor = key.split("/")[-1].split("_")[0]
OUT = ROOT / "data/raw/seaad/immune"; MAN = ROOT / "data/raw/seaad/manifest"; TMP = ROOT / "data/raw/seaad/tmp"
for d in (OUT, MAN, TMP): d.mkdir(parents=True, exist_ok=True)
if (MAN / f"{donor}.tsv").exists(): sys.exit(0)
url = "https://sea-ad-single-cell-profiling.s3.amazonaws.com/" + urllib.request.quote(key)
f = TMP / f"{donor}.h5ad"
with urllib.request.urlopen(url) as r, open(f, "wb") as w:
    etag = r.headers.get("ETag", "").strip('"'); n = 0
    while chunk := r.read(1 << 22): w.write(chunk); n += len(chunk)
a = ad.read_h5ad(f, backed="r")
idx = (a.obs["Subclass"].astype(str) == "Immune").values
s = a[idx].to_memory()
s.X = sp.csr_matrix(s.layers["UMIs"]).astype("float32"); del s.layers["UMIs"]
keep = ["Donor ID", "Sex", "Age at Death", "PMI", "Brain pH", "RIN", "Overall AD neuropathological Change", "Thal", "Braak", "CERAD score",
        "Overall CAA Score", "Highest Lewy Body Disease", "LATE", "Cognitive Status", "APOE Genotype", "Severely Affected Donor",
        "Neurotypical reference", "method", "library_prep", "Number of UMIs", "Genes detected", "Doublet score",
        "Fraction mitochondrial UMIs", "Class", "Subclass", "Supertype", "Used in analysis"]
s.obs = s.obs[[c for c in keep if c in s.obs.columns]].copy(); s.obsm = {}; s.uns = {}
s.write_h5ad(OUT / f"{donor}.h5ad", compression="gzip")
(MAN / f"{donor}.tsv").write_text(f"{key}\t{n}\t{etag}\t{s.n_obs}\n")
a.file.close(); f.unlink()
print(donor, n, s.n_obs)

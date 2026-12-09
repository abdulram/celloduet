#!/usr/bin/env python3
"""Phase 0: download GSE163577 processed matrices + series matrix; record checksums.
Source: GEO GSE163577 (Yang et al. 2022 Nature, doi:10.1038/s41586-021-04369-3)."""
import hashlib, pathlib, urllib.request, csv, gzip, re

BASE = "https://ftp.ncbi.nlm.nih.gov/geo"
RAW = pathlib.Path(__file__).resolve().parents[1] / "data" / "raw" / "GSE163577"
RAW.mkdir(parents=True, exist_ok=True)

def fetch(url, dest):
    if not dest.exists():
        print("GET", url)
        tmp = dest.with_suffix(dest.suffix + ".part")
        urllib.request.urlretrieve(url, tmp)
        tmp.rename(dest)
    h = hashlib.md5()
    with open(dest, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest(), dest.stat().st_size

rows = []
for name in ["filelist.txt"]:
    rows.append((name, *fetch(f"{BASE}/series/GSE163nnn/GSE163577/suppl/{name}", RAW / name)))
sm = "GSE163577_series_matrix.txt.gz"
rows.append((sm, *fetch(f"{BASE}/series/GSE163nnn/GSE163577/matrix/{sm}", RAW / sm)))

for line in (RAW / "filelist.txt").read_text().splitlines():
    parts = line.split("\t")
    if parts[0] == "File":
        fn = parts[1]
        gsm = fn.split("_")[0]
        url = f"{BASE}/samples/{gsm[:-3]}nnn/{gsm}/suppl/{fn}"
        rows.append((fn, *fetch(url, RAW / fn)))

with open(RAW / "MD5SUMS.tsv", "w") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["file", "md5", "bytes"])
    w.writerows(rows)
print(f"{len(rows)} files; manifest at {RAW/'MD5SUMS.tsv'}")

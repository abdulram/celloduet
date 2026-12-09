"""Count SEA-AD Multiregion Micro-PVM_1 nuclei per donor x region (Phase 1 power planning).
Streams the ABC-bucket metadata; reports the distribution only. No disease labels are joined,
so the output is blind to AD status (see decision log F5 on forking paths).
Usage: python3 -I pvm_counts_per_donor.py <out.csv>"""
import sys, csv, io, urllib.request
import pandas as pd
B = "https://allen-brain-cell-atlas.s3.us-west-2.amazonaws.com/metadata/"
MEMB = B + "SEA-AD-Multiregion-taxonomy/20260711/cell_to_cluster_membership.csv"
META = B + "SEA-AD-Multiregion-10X/20260801/cell_metadata.csv"
PVM = "CS20260630_SUPR_201"  # Micro-PVM_1 (cluster_annotation_term.csv)

def stream(url):
    return io.TextIOWrapper(urllib.request.urlopen(url, timeout=600), encoding="utf-8")

pvm, n_all = set(), 0
for r in csv.DictReader(stream(MEMB)):
    n_all += 1
    if r["label"] == PVM:
        pvm.add(r["cell_label"])
rows = []
for r in csv.DictReader(stream(META)):
    if r["cell_label"] in pvm:
        rows.append((r["donor_label"], r["feature_matrix_label"].replace("-10X", ""), float(r["umi_count"])))
df = pd.DataFrame(rows, columns=["donor", "region", "umi"])
c = df.groupby(["donor", "region"]).size().rename("n_pvm").reset_index()
c.to_csv(sys.argv[1], index=False)
print(f"nuclei in membership file: {n_all}; Micro-PVM_1 nuclei: {len(pvm)} (matched in metadata: {len(df)})")
print("median UMI per PVM nucleus:", df.umi.median())
print("donors with any PVM:", c.donor.nunique(), "| donor-region units:", len(c))
print("PVM per donor (all regions):", c.groupby("donor").n_pvm.sum().describe().round(1).to_dict())
print("PVM per donor-region:", c.n_pvm.describe().round(1).to_dict())
print("per region, median PVM per donor:", c.groupby("region").n_pvm.median().to_dict())
for k in (5, 10, 20, 50):
    print(f"donor-region units with >= {k} PVM: {(c.n_pvm >= k).sum()} | donors with >= {k} summed: {(c.groupby('donor').n_pvm.sum() >= k).sum()}")

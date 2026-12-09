"""Lock the SEA-AD donor split (decision D9 / Q3).

Discovery : hold-out ~ 2:1, stratified by ADNC x APOE4 carrier x sex.
Within each stratum, donors are shuffled with a fixed seed and every 3rd donor
(positions 2, 5, 8, ...) goes to the hold-out. Only design variables are used;
no expression data or CPS are read.

Inputs (SEA-AD Multiregion donor tables from the Allen Brain Cell Atlas bucket):
  mr_donor.csv, mr_disease.csv
Usage: python3 -I make_seaad_split.py <mr_donor.csv> <mr_disease.csv> <out.csv>
"""
import sys, hashlib
import numpy as np, pandas as pd

SEED = 20261209
donor_f, dis_f, out_f = sys.argv[1:4]
d = pd.read_csv(donor_f)[["donor_label", "donor_sex", "donor_age_value", "PMI"]]
x = pd.read_csv(dis_f)[["donor_label", "Overall AD neuropathological Change", "APOE Genotype", "Overall CAA Score", "Braak", "Thal"]]
m = d.merge(x, on="donor_label", validate="1:1")
m["APOE4_carrier"] = m["APOE Genotype"].astype(str).str.contains("4")
m["ADNC"] = m["Overall AD neuropathological Change"]
m["stratum"] = m["ADNC"].astype(str) + "|E4=" + m["APOE4_carrier"].astype(str) + "|" + m["donor_sex"].astype(str)

rng = np.random.default_rng(SEED)
m = m.sort_values("donor_label").reset_index(drop=True)
m["set"] = "discovery"
for s, idx in m.groupby("stratum").groups.items():
    order = rng.permutation(np.array(sorted(idx)))
    m.loc[order[2::3], "set"] = "holdout"

m[["donor_label", "set", "stratum"]].to_csv(out_f, index=False)
print("input sha256:", {f: hashlib.sha256(open(f, "rb").read()).hexdigest()[:16] for f in (donor_f, dis_f)})
print(m["set"].value_counts().to_string())
print(pd.crosstab(m["ADNC"], m["set"]).to_string())
print(pd.crosstab(m["APOE4_carrier"], m["set"]).to_string())
print(pd.crosstab(m["donor_sex"], m["set"]).to_string())
print(pd.crosstab(m["Overall CAA Score"], m["set"]).to_string())
print(m.groupby("set")[["donor_age_value", "PMI"]].median().to_string())

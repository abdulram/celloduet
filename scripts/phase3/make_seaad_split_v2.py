"""Locked SEA-AD donor split v2 (decision P10: add CAA balance). Supersedes v1, which was never used.

Rule (pre-specified 2026-12-09, before any expression data were read):
  - Hold-out size and ADNC composition fixed at the v1 counts: High 12, Intermediate 6, Low 3, Not AD 2 (n = 23).
  - For seed = 0, 1, 2, ...: draw a hold-out by sampling those counts within each ADNC level (numpy default_rng(seed)).
  - Accept the FIRST seed where, between hold-out and discovery:
      |diff in proportion| <= 0.10 for APOE4 carrier, female, any CAA, moderate-or-severe CAA;
      |diff in median age at death| <= 2 years.
Only design variables are read (mr_donor.csv, mr_disease.csv).
Usage: python3 -I make_seaad_split_v2.py <mr_donor.csv> <mr_disease.csv> <out.csv>
"""
import sys, hashlib
import numpy as np, pandas as pd

donor_f, dis_f, out_f = sys.argv[1:4]
d = pd.read_csv(donor_f)[["donor_label", "donor_sex", "donor_age_value", "PMI"]]
x = pd.read_csv(dis_f)[["donor_label", "Overall AD neuropathological Change", "APOE Genotype", "Overall CAA Score"]]
m = d.merge(x, on="donor_label", validate="1:1").sort_values("donor_label").reset_index(drop=True)
m["ADNC"] = m["Overall AD neuropathological Change"]
m["E4"] = m["APOE Genotype"].astype(str).str.contains("4")
m["female"] = m["donor_sex"].eq("Female")
m["caa_any"] = ~m["Overall CAA Score"].eq("Not identified")
m["caa_modsev"] = m["Overall CAA Score"].isin(["Moderate", "Severe"])
COUNTS = {"High": 12, "Intermediate": 6, "Low": 3, "Not AD": 2}
assert set(m.ADNC) == set(COUNTS), set(m.ADNC)

def ok(h):
    dsc = ~h
    for c in ["E4", "female", "caa_any", "caa_modsev"]:
        if abs(m.loc[h, c].mean() - m.loc[dsc, c].mean()) > 0.10:
            return False
    return abs(m.loc[h, "donor_age_value"].median() - m.loc[dsc, "donor_age_value"].median()) <= 2

for seed in range(100000):
    rng = np.random.default_rng(seed)
    h = np.zeros(len(m), bool)
    for lvl, k in COUNTS.items():
        idx = np.flatnonzero(m.ADNC.eq(lvl).values)
        h[rng.choice(idx, k, replace=False)] = True
    if ok(h):
        break
else:
    sys.exit("no acceptable split")
m["set"] = np.where(h, "holdout", "discovery")
m[["donor_label", "set"]].to_csv(out_f, index=False)
print("accepted seed:", seed)
print("inputs sha256:", {f.split('/')[-1]: hashlib.sha256(open(f, 'rb').read()).hexdigest() for f in (donor_f, dis_f)})
print("output sha256:", hashlib.sha256(open(out_f, 'rb').read()).hexdigest())
print(m.groupby("set")[["E4", "female", "caa_any", "caa_modsev"]].mean().round(3).to_string())
print(m.groupby("set")[["donor_age_value", "PMI"]].median().to_string())
print(pd.crosstab(m["ADNC"], m["set"]).to_string())
print(pd.crosstab(m["Overall CAA Score"], m["set"]).to_string())

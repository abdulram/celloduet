#!/usr/bin/env python3
"""Phase 0: sample/donor metadata. Joins GEO series matrix (sample titles, files)
with paper Supp. Table 1 (MOESM2; donor clinical/pathology). Writes data/processed/sample_metadata.tsv."""
import gzip, pathlib, re, pandas as pd
ROOT = pathlib.Path(__file__).resolve().parents[1]
RAW = ROOT / "data/raw"
out = ROOT / "data/processed"; out.mkdir(parents=True, exist_ok=True)

# GEO series matrix: titles + accessions + file names
rows = {}
with gzip.open(RAW / "GSE163577/GSE163577_series_matrix.txt.gz", "rt") as f:
    for line in f:
        if line.startswith(("!Sample_title", "!Sample_geo_accession", "!Sample_supplementary_file_1")):
            k, *v = line.rstrip("\n").split("\t")
            rows[k] = [x.strip('"') for x in v]
geo = pd.DataFrame({"title": rows["!Sample_title"], "gsm": rows["!Sample_geo_accession"],
                    "file": [u.rsplit("/", 1)[1] for u in rows["!Sample_supplementary_file_1"]]})
# "Control 3 Hpc" -> donor NCI 3, region Hippocampus. GEO numbering == paper numbering
# (verified: cortex subset = Control 1,6,7,8 / AD 4-7 in both, and file-name codes link Ctx to Hpc libraries).
m = geo["title"].str.extract(r"^(Control|AD) (\d+) (Hpc|Ctx)$")
geo["region"] = m[2].map({"Hpc": "Hippocampus", "Ctx": "Superior frontal cortex"})
geo["sample_code"] = geo["file"].str.replace(r"^GSM\d+_", "", regex=True).str.replace("_filtered_feature_bc_matrix.tar.gz", "", regex=False)
# Hippocampus: GEO title number == paper donor number (Control n -> NCI n, AD n -> AD n).
# Cortex: GEO renumbers (Control 1-4 Ctx, AD 1-4 Ctx), so link each cortex library to its donor via the
# library code: letter O -> digit 0, keep digits + C/AD tag (e.g. O3_O3C -> 03_03_C == hippocampus "Control 6").
def key(code):
    c = code.replace("_Ctx", "").replace("O", "0")
    nums = re.findall(r"\d+", c); tag = "AD" if "AD" in c else "C"
    return "_".join(n.zfill(2) for n in nums) + "_" + tag
hpc = geo["region"] == "Hippocampus"
geo.loc[hpc, "donor"] = (m[0].map({"Control": "NCI", "AD": "AD"}) + " " + m[1])[hpc]
k2d = dict(zip(geo.loc[hpc, "sample_code"].map(key), geo.loc[hpc, "donor"]))
geo.loc[~hpc, "donor"] = geo.loc[~hpc, "sample_code"].map(key).map(k2d)
assert geo["donor"].notna().all(), geo[geo["donor"].isna()]
# library prefix (01..05, H2004; cortex O1..O5) — candidate processing batch (inferred, see decisions.md)
geo["batch_prefix"] = geo["sample_code"].str.extract(r"^([0-9O]\d|H\d+)")[0].str.replace("O", "0", regex=False)

st1 = pd.read_excel(RAW / "paper_supp/MOESM2_ESM.xlsx")
st1 = st1.rename(columns={"Patient ID": "donor", "Age": "age", "Sex": "sex", "PMI (hours)": "pmi_h",
    "Clinical AD or not": "clinical_dx", "AD on histopath ": "path_dx", "Braak": "braak", "CERAD": "cerad",
    "ApoE genotype": "apoe", "Amyloid (plaques)": "amyloid_any", "Unnamed: 14": "amyloid_notes",
    "Tau (tangles)": "tau_any", "Unnamed: 16": "tau_notes"})
donor = st1.drop_duplicates("donor")[["donor", "age", "sex", "pmi_h", "clinical_dx", "path_dx", "braak",
    "cerad", "apoe", "amyloid_any", "amyloid_notes", "tau_any", "tau_notes"]]
meta = geo.merge(donor, on="donor", how="left", validate="many_to_one")
meta["diagnosis"] = meta["donor"].str.split().str[0]
# cross-check: every GEO sample's region is listed for that donor in ST1
pairs = set(zip(st1["donor"], st1["Brain region profiled"]))
meta["in_ST1"] = [(d, r) in pairs for d, r in zip(meta["donor"], meta["region"])]
assert meta["in_ST1"].all(), meta[~meta["in_ST1"]]
meta.to_csv(out / "sample_metadata.tsv", sep="\t", index=False)
donor.to_csv(out / "donor_metadata.tsv", sep="\t", index=False)
print(meta[["gsm", "title", "sample_code", "batch_prefix", "donor", "region", "age", "sex", "braak", "cerad", "apoe", "amyloid_any"]].to_string())

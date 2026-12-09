"""Build PVM pseudobulk (donor x region) for gate G4, discovery donors only.

Input: output of extract_seaad_myeloid.py (pvm_<region>.npz + _obs.csv, genes.csv).
Frozen checker v1, G1 snRNA rule applied per nucleus:
  doublet_score < 0.3; >= 2 of MRC1, CD163, LYVE1, F13A1, SIGLEC1, MS4A7 detected
  (>= 1 UMI); <= 1 UMI summed over P2RY12, TMEM119, CX3CR1.
Then raw counts are summed per donor x region; units with < 10 nuclei are dropped (G4).
Batch = the unit's majority library_method (library.csv). doublet_score and
library_label are joined from cell_metadata.csv by cell_label for the kept nuclei only.
Covariates: donor sex, age, PMI, APOE4 carrier, ADNC; local CPS (Aβ, pTau) per
donor x region from Global_and_Local_CPS.20260105.csv (LEC has no local CPS: kept in the
table with NA so the loss is visible; G4 models drop it).
Outputs (<out>): pvm_pb_counts.npz (units x genes), pvm_pb_counts.mtx (genes x units), pvm_pb_units.csv, genes.csv,
pvm_g1_filter_summary.csv, build.log
Usage: python3 -I build_pvm_pseudobulk.py <myeloid_dir> <donor.csv> <disease.csv> <cps.csv> <split.csv> <out>
"""
import sys, os, io, csv, glob, urllib.request, numpy as np, pandas as pd, scipy.sparse as sp
mdir, donor_csv, dis_csv, cps_csv, split_csv, out = sys.argv[1:7]
os.makedirs(out, exist_ok=True)
S3 = "https://allen-brain-cell-atlas.s3.us-west-2.amazonaws.com/metadata/SEA-AD-Multiregion-10X/20260801/"
L = []
def log(*a):
    m = " ".join(str(x) for x in a); print(m, flush=True); L.append(m)

genes = pd.read_csv(f"{mdir}/genes.csv").gene_symbol.values
gi = {g: i for i, g in enumerate(genes)}
mats, obs = [], []
for f in sorted(glob.glob(f"{mdir}/pvm_*_obs.csv")):
    reg = os.path.basename(f)[4:-8]
    mats.append(sp.load_npz(f"{mdir}/pvm_{reg}.npz")); obs.append(pd.read_csv(f))
X = sp.vstack(mats).tocsr(); o = pd.concat(obs, ignore_index=True)
log("PVM nuclei (discovery, all regions):", X.shape[0], "| regions:", sorted(o.region.unique()))

disc = set(pd.read_csv(split_csv).query("set == 'discovery'").donor_label)
assert set(o.donor_label) <= disc, "hold-out donor found in extracted data"

keep = set(o.cell_label)
meta = {}
for r in csv.DictReader(io.TextIOWrapper(urllib.request.urlopen(S3 + "cell_metadata.csv", timeout=600))):
    if r["cell_label"] in keep:
        meta[r["cell_label"]] = (float(r["doublet_score"]), r["library_label"])
o["doublet_score"] = [meta[c][0] for c in o.cell_label]
o["library_label"] = [meta[c][1] for c in o.cell_label]
lib = pd.read_csv(io.StringIO(urllib.request.urlopen(S3 + "library.csv").read().decode()))
o = o.merge(lib[["library_label", "library_method"]], on="library_label", how="left")

def ndet(gs): return np.asarray((X[:, [gi[g] for g in gs]] > 0).sum(1)).ravel()
bam_n = ndet(["MRC1", "CD163", "LYVE1", "F13A1", "SIGLEC1", "MS4A7"])
mg_umi = np.asarray(X[:, [gi[g] for g in ["P2RY12", "TMEM119", "CX3CR1"]]].sum(1)).ravel()
f_dbl = o.doublet_score.values < 0.3; f_bam = bam_n >= 2; f_mg = mg_umi <= 1
ok = f_dbl & f_bam & f_mg
summ = pd.DataFrame(dict(step=["all", "doublet<0.3", "+>=2 BAM markers", "+<=1 microglial UMI"],
                         nuclei=[len(o), f_dbl.sum(), (f_dbl & f_bam).sum(), ok.sum()]))
log(summ.to_string(index=False)); summ.to_csv(f"{out}/pvm_g1_filter_summary.csv", index=False)
X = X[ok]; o = o[ok].reset_index(drop=True)

o["unit"] = o.donor_label + "|" + o.region
units = sorted(o.unit.unique()); ui = {u: k for k, u in enumerate(units)}
A = sp.csr_matrix((np.ones(len(o)), (o.unit.map(ui).values, np.arange(len(o)))), shape=(len(units), len(o)))
PB = (A @ X).tocsr()
U = o.groupby("unit").agg(donor_label=("donor_label", "first"), region=("region", "first"),
                          n_nuclei=("cell_label", "size"),
                          batch=("library_method", lambda s: s.value_counts().index[0]),
                          batch_purity=("library_method", lambda s: s.value_counts(normalize=True).iloc[0])).loc[units]
dn = pd.read_csv(donor_csv); ds = pd.read_csv(dis_csv)
dn = dn[["donor_label", "donor_sex", "donor_age_value", "PMI"]].rename(columns={"donor_age_value": "age", "donor_sex": "sex"})
ds = ds[["donor_label", "Overall AD neuropathological Change", "APOE Genotype"]].rename(
    columns={"Overall AD neuropathological Change": "adnc", "APOE Genotype": "apoe"})
ds["apoe4"] = ds.apoe.astype(str).str.contains("4").astype(int)
cps = pd.read_csv(cps_csv).rename(columns={"Donor ID": "donor_label", "Brain Region": "region"})
U = (U.reset_index().merge(dn, on="donor_label", how="left").merge(ds, on="donor_label", how="left")
     .merge(cps[["donor_label", "region", "CPS_Local_ABeta", "CPS_Local_pTau"]], on=["donor_label", "region"], how="left"))
U["pass_min10"] = U.n_nuclei >= 10
log("units:", len(U), "| with >= 10 nuclei:", int(U.pass_min10.sum()),
    "| donors with >= 1 such unit:", U[U.pass_min10].donor_label.nunique(),
    "| such units lacking local CPS:", int((U.pass_min10 & U.CPS_Local_ABeta.isna()).sum()))
log(U[U.pass_min10].groupby("region").size().to_string())
log("batch purity (units >= 10): median", U[U.pass_min10].batch_purity.median().round(3),
    "min", U[U.pass_min10].batch_purity.min().round(3))
sp.save_npz(f"{out}/pvm_pb_counts.npz", PB)
import scipy.io; scipy.io.mmwrite(f"{out}/pvm_pb_counts.mtx", PB.T.tocoo())  # genes x units, for R
U.to_csv(f"{out}/pvm_pb_units.csv", index=False)
pd.DataFrame(dict(gene_symbol=genes)).to_csv(f"{out}/genes.csv", index=False)
open(f"{out}/build.log", "w").write("\n".join(L) + "\n")

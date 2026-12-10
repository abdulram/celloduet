"""Build a strict 1:1 mouse -> human ortholog table from MGI HOM_MouseHumanSequence.rpt (checker v2 §5, F2).

A homology class (DB Class Key) is kept only if it has exactly one distinct mouse and one distinct human symbol,
and neither symbol appears in any other class.
No case-folding of symbols is used anywhere.

Usage: python3 -I build_mouse_human_orthologs.py <HOM_MouseHumanSequence.rpt> <lr_db_dir> <xenium_cell_feature_matrix.h5> <out_dir>
Outputs: mouse_human_1to1.csv, ortholog_coverage.md
"""
import sys, os, hashlib, h5py, pandas as pd

rpt, dbdir, h5, out = sys.argv[1:5]
os.makedirs(out, exist_ok=True)
sha = hashlib.sha256(open(rpt, "rb").read()).hexdigest()
t = pd.read_csv(rpt, sep="\t", dtype=str)
t = t[t["NCBI Taxon ID"].isin(["10090", "9606"])].drop_duplicates(["DB Class Key", "NCBI Taxon ID", "Symbol"])
# a symbol that sits in more than one homology class is ambiguous: drop those classes entirely
multi = t.groupby(["NCBI Taxon ID", "Symbol"])["DB Class Key"].transform("nunique") > 1
t = t[~t["DB Class Key"].isin(t.loc[multi, "DB Class Key"])]
n = t.groupby(["DB Class Key", "NCBI Taxon ID"]).size().unstack(fill_value=0)
one = n[(n.get("10090", 0) == 1) & (n.get("9606", 0) == 1)].index
k = t[t["DB Class Key"].isin(one)]
m = k[k["NCBI Taxon ID"] == "10090"].set_index("DB Class Key")["Symbol"]
h = k[k["NCBI Taxon ID"] == "9606"].set_index("DB Class Key")["Symbol"]
tab = pd.DataFrame({"mouse": m, "human": h}).dropna().reset_index()
assert tab["mouse"].is_unique and tab["human"].is_unique
tab.to_csv(os.path.join(out, "mouse_human_1to1.csv"), index=False)

# coverage of the project LR DB on the mouse Xenium panel
f = h5py.File(h5, "r")["matrix"]["features"]
panel = [g.decode() for g, ft in zip(f["name"][:], f["feature_type"][:]) if ft.decode() == "Gene Expression"]
m2h = dict(zip(tab["mouse"], tab["human"]))
mapped = {m2h[g] for g in panel if g in m2h}
lig = pd.read_csv(os.path.join(dbdir, "ligands.csv"), dtype=str).set_index("id")
rec = pd.read_csv(os.path.join(dbdir, "receptors.csv"), dtype=str).set_index("id")
mode = pd.read_csv(os.path.join(dbdir, "interaction_type.csv"), dtype=str).set_index("id")["mode"]
def genes(r): return [g for g in r.dropna().tolist() if g]
full = [i for i in lig.index if all(g in mapped for g in genes(lig.loc[i]) + genes(rec.loc[i]))]
dbg = set(g for i in lig.index for g in genes(lig.loc[i]) + genes(rec.loc[i]))
miss_db = sorted(g for g in dbg if g not in set(tab["human"]))
lines = [
    "# Mouse-human ortholog coverage (checker v2 §5)", "",
    f"- Source: MGI HOM_MouseHumanSequence.rpt, sha256 `{sha}`",
    f"- Homology classes with exactly 1 mouse + 1 human gene: **{len(tab):,}**",
    f"- Mouse panel genes (Gene Expression): {len(panel):,}; with a 1:1 human ortholog: **{len(mapped):,}**; dropped (no 1:1): {len(panel) - len(mapped):,}",
    f"- Project LR DB v1 genes: {len(dbg):,}; with no 1:1 mouse ortholog at all: {len(miss_db)} ({', '.join(miss_db[:40])}{' …' if len(miss_db) > 40 else ''})",
    f"- LR interactions fully scorable on the mouse panel via 1:1 orthologs: **{len(full):,} of {len(lig):,}** "
    f"(diffusion {sum(mode[i] == 'diffusion-dependent' for i in full):,}; contact {sum(mode[i] != 'diffusion-dependent' for i in full):,})",
    "- Positive controls: " + ", ".join(f"{c} {'yes' if c in full else 'NO'}" for c in ["CSF1__CSF1R", "IL34__CSF1R", "PDGFB__PDGFRB", "VEGFC__KDR"]),
]
open(os.path.join(out, "ortholog_coverage.md"), "w").write("\n".join(lines) + "\n")
print("\n".join(lines))

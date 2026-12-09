"""Build the project ligand-receptor table (Phase 2, task 2).

Source: CellPhoneDB v5 data (ventolab/cellphonedb-data, commit 71ffa8a) plus
resources/lr_curated_additions.csv (each row with a PubMed-verified reference).

Rules (decided before scoring any data; see decision log):
  * keep protein-protein interactions only (is_ppi == True): non-PPI rows use
    biosynthetic enzymes as stand-ins for small-molecule ligands, which a
    co-expression score cannot interpret as ligand abundance;
  * keep directionality Ligand-Receptor and Adhesion-Adhesion;
  * orientation: partner_a = ligand, partner_b = receptor; if partner_a is flagged
    receptor and partner_b is not, swap (logged);
  * complexes (e.g. integrins) are expanded to all subunits; CytoSignal combines
    subunits of a complex, so integrins are no longer dropped (finding F1);
  * mode: diffusion-dependent if the ligand (protein or complex) is flagged
    secreted in CellPhoneDB, else contact-dependent;
  * curated additions use the mode written in the curated table;
  * exact duplicates (same ligand set, receptor set, mode) are removed.

Outputs (resources/lr_db_v1/): interaction_type.csv, ligands.csv, receptors.csv,
g_to_u.csv, lr_table_readable.csv, build.log.  These feed cytosignal::formatLRDB.

Usage: python3 -I build_lr_db.py <cellphonedb-data/data dir> <curated.csv> <out_dir> <fallback_g_to_u.csv>

Genes absent from CellPhoneDB v5 gene_input (only curated ones) take their UniProt
ID from CytoSignal v0.5.1's shipped g_to_u (resources/cytosignal_v051_g_to_u.csv).
"""
import sys, os, hashlib
import pandas as pd

src, curated_path, out, fallback = sys.argv[1:5]
os.makedirs(out, exist_ok=True)
log_lines = []
def log(*a):
    m = " ".join(str(x) for x in a); print(m); log_lines.append(m)

it = pd.read_csv(f"{src}/interaction_input.csv")
cx = pd.read_csv(f"{src}/complex_input.csv")
pr = pd.read_csv(f"{src}/protein_input.csv")
ge = pd.read_csv(f"{src}/gene_input.csv")
for f in ["interaction_input.csv", "complex_input.csv", "protein_input.csv", "gene_input.csv"]:
    log(f, hashlib.sha256(open(f"{src}/{f}", "rb").read()).hexdigest())

u2g = ge.drop_duplicates("uniprot").set_index("uniprot")["gene_name"].to_dict()
ucols = [c for c in cx.columns if c.startswith("uniprot_")]
cx_sub = {r.complex_name: [r[c] for c in ucols if isinstance(r[c], str)] for _, r in cx.iterrows()}
flags = {}
for _, r in pr.iterrows():
    flags[r.uniprot] = dict(secreted=bool(r.secreted), receptor=bool(r.receptor))
for _, r in cx.iterrows():
    flags[r.complex_name] = dict(secreted=bool(r.secreted), receptor=bool(r.receptor))

def genes(partner):
    subs = cx_sub.get(partner, [partner])
    g = [u2g.get(u) for u in subs]
    return None if any(x is None for x in g) else sorted(g)

log("CellPhoneDB v5 interactions:", len(it))
d = it[it.is_ppi.astype(str).str.upper().eq("TRUE")]
log("after is_ppi:", len(d))
d = d[d.directionality.isin(["Ligand-Receptor", "Adhesion-Adhesion"])]
log("after directionality filter:", len(d))

rows, swapped, unmapped = [], 0, 0
for _, r in d.iterrows():
    a, b = r.partner_a, r.partner_b
    fa, fb = flags.get(a, {}), flags.get(b, {})
    if fa.get("receptor") and not fb.get("receptor") and r.directionality == "Ligand-Receptor":
        a, b = b, a; fa, fb = fb, fa; swapped += 1
    lg, rg = genes(a), genes(b)
    if lg is None or rg is None:
        unmapped += 1; continue
    mode = "diffusion-dependent" if fa.get("secreted") else "contact-dependent"
    rows.append(dict(id=r.id_cp_interaction, ligand="+".join(lg), receptor="+".join(rg),
                     mode=mode, source="CellPhoneDB v5", classification=r.classification, ref=r.source))
log("swapped to ligand-first:", swapped, "; dropped (gene unmapped):", unmapped)

cur = pd.read_csv(curated_path)
for _, r in cur.iterrows():
    rows.append(dict(id=f"CUR-{r.add_id}", ligand="+".join(sorted(r.ligand_genes.split("+"))),
                     receptor="+".join(sorted(r.receptor_genes.split("+"))),
                     mode="diffusion-dependent" if r["mode"] == "diffusible" else "contact-dependent",
                     source="curated", classification=r.reason_added, ref=f"PMID:{r.pmid}"))
tab = pd.DataFrame(rows)
n0 = len(tab)
tab = tab.drop_duplicates(["ligand", "receptor", "mode"], keep="first")
# CellPhoneDB v5 leaves id_cp_interaction empty for most rows: use readable,
# stable IDs "LIGAND__RECEPTOR" (curated rows keep their CUR- prefix as source).
tab["cpdb_id"] = tab["id"]
tab["id"] = tab.ligand + "__" + tab.receptor
assert not tab.id.duplicated().any(), tab[tab.id.duplicated(keep=False)]
log("curated rows:", len(cur), "; duplicates removed:", n0 - len(tab), "; final interactions:", len(tab))
log(tab["mode"].value_counts().to_string())
nint = tab.receptor.str.contains("ITG").sum()
log("interactions with an integrin receptor:", nint)
for g in ["SPP1", "APOE", "CSF1", "IL34", "PDGFB"]:
    log(g, "pairs:", "; ".join(tab[tab.ligand.str.split("+").apply(lambda x: g in x)].receptor))

tab.to_csv(f"{out}/lr_table_readable.csv", index=False)
tab[["id", "mode"]].to_csv(f"{out}/interaction_type.csv", index=False)
def wide(col):
    parts = tab[col].str.split("+")
    k = parts.apply(len).max()
    w = pd.DataFrame(parts.tolist(), columns=[f"{col}{i+1}" for i in range(k)])
    w.insert(0, "id", tab["id"].values)
    return w
wide("ligand").to_csv(f"{out}/ligands.csv", index=False)
wide("receptor").to_csv(f"{out}/receptors.csv", index=False)
used = sorted(set(sum((x.split("+") for x in pd.concat([tab.ligand, tab.receptor])), [])))
g2u = ge[ge.gene_name.isin(used)].drop_duplicates("gene_name")[["gene_name", "uniprot"]]
fb = pd.read_csv(fallback)
add = fb[fb.gene_name.isin(set(used) - set(g2u.gene_name))][["gene_name", "uniprot"]]
log("UniProt from CytoSignal fallback table:", add.to_dict("records"))
g2u = pd.concat([g2u, add])
missing = sorted(set(used) - set(g2u.gene_name))
log("genes:", len(used), "; still without UniProt:", missing)
assert not missing
g2u.to_csv(f"{out}/g_to_u.csv", index=False)
open(f"{out}/build.log", "w").write("\n".join(log_lines) + "\n")

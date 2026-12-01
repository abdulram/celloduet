"""Resolve frozen gene-set definitions against the facility annotation and write
gene_sets/ outputs. Uses only the annotation columns (gene_id, gene_name, gene_biotype);
no expression values or test results are read."""
import gzip, hashlib, json, os, re, sys, datetime
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
REPO = os.path.dirname(ROOT)
sys.path.insert(0, HERE)
import gene_set_definitions as G

ann = pd.read_csv(os.path.join(REPO, "sorted_glia_55ZS67/data/55ZS67-expression-matrix.tsv.gz"),
                  sep="\t", usecols=["gene_id", "gene_name", "gene_biotype"])
ann = ann[~ann.gene_id.str.startswith("ERCC")]
sym2ids = ann.groupby("gene_name").gene_id.apply(list).to_dict()
pc = ann[ann.gene_biotype == "protein_coding"]

def resolve(sym):
    if sym.startswith("re:"):
        pat = re.compile(sym[3:])
        hits = pc[pc.gene_name.str.match(pat)]
        return [(r.gene_name, r.gene_id, "family_regex") for r in hits.itertuples()]
    for cand in G.ALIASES.get(sym, [sym]):
        if cand in sym2ids:
            ids = sym2ids[cand]
            # prefer protein-coding id when a symbol maps to several ids
            pcids = [i for i in ids if i in set(pc.gene_id)]
            gid = (pcids or ids)[0]
            note = "exact" if cand == sym else f"alias:{sym}->{cand}"
            if len(ids) > 1:
                note += f";multi_id({len(ids)})"
            return [(cand, gid, note)]
    return [(sym, "", "NOT_IN_ANNOTATION")]

# previously seen (tested before this brief) sets
prior = {}
for line in open(os.path.join(REPO, "sorted_glia_55ZS67/data/modules.gmt")):
    p = line.rstrip("\n").split("\t"); prior["modules.gmt:" + p[0]] = set(p[2:])
for f in ["composition_confounding_analysis/tables/spp1_pathway_sets_long.tsv"]:
    d = pd.read_csv(os.path.join(REPO, f), sep="\t")
    for s, g in d.groupby("set"):
        if not s.startswith("H_"):
            prior["dura_sets:" + s] = set(g.gene)
d = pd.read_csv(os.path.join(REPO, "sorted_glia_55ZS67/tables/CD11b_pathway_sets_long.tsv"), sep="\t")
for s, g in d[d.universe == "all_genes"].groupby("set"):
    if not s.startswith("H_"):
        prior["cd11b_sets:" + s] = set(g.gene)

rows, summ = [], []
for m in G.M:
    res = []
    for s in m["genes"]:
        res.extend(resolve(s))
    seen = set()
    res = [r for r in res if not (r[0] in seen or seen.add(r[0]))]
    found = [r for r in res if r[1]]
    syms = set(r[0] for r in found)
    best, bestf = "", 0.0
    for k, v in prior.items():
        if syms:
            f = len(syms & v) / len(syms)
            if f > bestf:
                best, bestf = k, f
    for r in res:
        rows.append(dict(module=m["module"], hypothesis=m["hypothesis"], subhypothesis=m["subhypothesis"],
                         gene_symbol_mouse=r[0], ensembl_gene_id=r[1], mapping=r[2], species="Mus musculus",
                         evidence_class=m["evidence_class"], role=m["role"]))
    summ.append(dict(module=m["module"], hypothesis=m["hypothesis"], subhypothesis=m["subhypothesis"],
                     n_defined=len(m["genes"]), n_resolved=len(found),
                     n_not_in_annotation=sum(1 for r in res if not r[1]),
                     evidence_class=m["evidence_class"], role=m["role"], expected_direction=m["expected_direction"],
                     rationale=m["rationale"], source=m["source"],
                     prior_seen_overlap=f"{best} ({bestf:.0%})" if bestf > 0 else "none",
                     blind_status=("not blind (>=50% overlap with a previously tested set)" if bestf >= 0.5 else
                                   "partly seen (20-50% overlap)" if bestf >= 0.2 else "blind"),
                     status="FROZEN_pre_enrichment", genes=";".join(sorted(syms))))

out = os.path.join(ROOT, "gene_sets")
long = pd.DataFrame(rows); S = pd.DataFrame(summ)
long.to_csv(os.path.join(out, "hypothesis_gene_sets_long.tsv"), sep="\t", index=False)
S.to_csv(os.path.join(out, "hypothesis_gene_sets.tsv"), sep="\t", index=False)
with open(os.path.join(out, "hypothesis_gene_sets_ensembl.gmt"), "w") as fh:
    for m, g in long[long.ensembl_gene_id != ""].groupby("module", sort=False):
        fh.write("\t".join([m, "FROZEN"] + list(g.ensembl_gene_id)) + "\n")
with open(os.path.join(out, "amyloid_model_module_map.json"), "w") as fh:
    json.dump(G.MODEL_MAP, fh, indent=1)
missing = [x for v in G.MODEL_MAP.values() for x in v if x not in set(S.module)]
assert not missing, missing

h = hashlib.sha256()
for f in ["hypothesis_gene_sets.tsv", "hypothesis_gene_sets_long.tsv", "hypothesis_gene_sets_ensembl.gmt", "amyloid_model_module_map.json"]:
    h.update(open(os.path.join(out, f), "rb").read())
h.update(open(os.path.join(HERE, "gene_set_definitions.py"), "rb").read())
with open(os.path.join(out, "FREEZE_MANIFEST.txt"), "w") as fh:
    fh.write(f"Frozen: {datetime.datetime.now(datetime.timezone.utc).replace(tzinfo=None).isoformat()}Z\nSHA256 (definitions + outputs): {h.hexdigest()}\n"
             f"Modules: {len(S)}; gene-module rows: {len(long)}; unresolved symbols: {(long.ensembl_gene_id=='').sum()}\n"
             "No enrichment result had been computed when these sets were frozen. See gene_set_definitions.py docstring for the blindness disclosure.\n")
print(S.groupby("hypothesis").size())
print("unresolved:", long[long.ensembl_gene_id == ""][["module", "gene_symbol_mouse"]].to_string())
print(S.blind_status.value_counts())
print(S[S.n_resolved < 4][["module", "n_resolved"]])

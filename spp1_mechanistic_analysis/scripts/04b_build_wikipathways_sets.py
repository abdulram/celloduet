"""Mouse WikiPathways gene sets from the official wikipathways/wikipathways-database GitHub repository
(sparse checkout of pathways/*/*-info.json and *-datanodes.tsv; commit recorded below). Ensembl column used directly."""
import glob, json, os, re, subprocess, sys
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *

WP = sys.argv[1]  # path to the sparse checkout
commit = subprocess.run(["git", "-C", WP, "log", "-1", "--format=%H %cd"], capture_output=True, text=True).stdout.strip()
de = pd.read_csv(P("results/differential_expression/complete_differential_expression.tsv"), sep="\t", usecols=["gene_id", "stat"])
uni = set(de.gene_id[de.stat.notna()])
sets, desc = {}, {}
for info in glob.glob(os.path.join(WP, "pathways/*/*-info.json")):
    j = json.load(open(info))
    if "Mus musculus" not in j.get("organisms", []):
        continue
    dn = info.replace("-info.json", "-datanodes.tsv")
    if not os.path.exists(dn):
        continue
    lines = open(dn, encoding="utf-8", errors="replace").read().splitlines()
    ids = set()
    for ln in lines[1:]:  # some rows carry extra tab-separated fields; parse by line
        f = ln.split("\t")
        if len(f) > 1 and f[1] in ("GeneProduct", "Protein", "Rna"):
            ids.update(re.findall(r"ENSMUSG\d{11}", ln))
    ids &= uni
    if 10 <= len(ids) <= 500:
        nm = "WP_" + re.sub(r"[^A-Za-z0-9]+", "_", j["title"]).strip("_") + "__" + j["wpid"]
        sets[nm] = sorted(ids); desc[nm] = f"{j['wpid']} | {j['title']} | last-edited {j.get('last-edited','')}"
with open(P("gene_sets/global/WikiPathways_mouse_ensembl.gmt"), "w") as fh:
    for k, v in sets.items():
        fh.write("\t".join([k, desc[k]] + v) + "\n")
open(P("gene_sets/global/WikiPathways_source.txt"), "w").write(
    f"Source: https://github.com/wikipathways/wikipathways-database (official WikiPathways repository)\nCommit: {commit}\n"
    f"Mouse pathways with 10-500 tested genes: {len(sets)}\nGene IDs: Ensembl column of *-datanodes.tsv (GeneProduct/Protein/Rna nodes)\n")
print(len(sets), commit)

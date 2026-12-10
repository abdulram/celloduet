"""Phase 4.4: TF (CollecTRI) and pathway (PROGENy, top 500) activity inference with decoupler ULM on the moderated t
of each DE model (both-region primary + hippocampus). Networks downloaded via OmniPath, saved in data/raw/omnipath/.
BH FDR within (model x resource). Also reports, per TF, how many of its targets are ambient-prone."""
import sys, pathlib
import numpy as np, pandas as pd, decoupler as dc
from statsmodels.stats.multitest import multipletests
root = pathlib.Path(__file__).resolve().parents[1]; tab = root / "results/tables"; out = tab / "decoupler"; out.mkdir(exist_ok=True)
nets = {"CollecTRI": pd.read_csv(root / "data/raw/omnipath/collectri_human.tsv", sep="\t")[["source", "target", "weight"]],
        "PROGENy": pd.read_csv(root / "data/raw/omnipath/progeny_human_top500.tsv", sep="\t")[["source", "target", "weight"]]}
amb = set(pd.read_csv(root / "data/processed/pseudobulk/ambient_prone_genes.tsv", sep="\t")["Gene"])
rows = []
for sfx in ["_bothregions", ""]:
    for k in ["microglia", "BAM", "interaction"]:
        d = pd.read_csv(tab / f"DE_{k}{sfx}.tsv", sep="\t").drop_duplicates("gene").set_index("gene")
        mat = d[["t"]].T; mat.index = [f"{k}{sfx or '_hippocampus'}"]
        for rn, net in nets.items():
            es, pv = dc.mt.ulm(data=mat, net=net, tmin=5 if rn == "CollecTRI" else 5, verbose=False)
            r = pd.DataFrame({"source": es.columns, "score": es.iloc[0].values, "pvalue": pv.iloc[0].values})
            r["padj"] = multipletests(r.pvalue, method="fdr_bh")[1]
            tg = net[net.target.isin(d.index)].groupby("source")["target"]
            r["n_targets_tested"] = r.source.map(tg.size()); r["n_targets_ambient"] = r.source.map(tg.apply(lambda x: len(set(x) & amb)))
            r["model"], r["resource"], r["universe"] = mat.index[0], rn, len(d)
            rows.append(r)
R = pd.concat(rows).sort_values(["model", "resource", "pvalue"])
R.to_csv(out / "decoupler_all.tsv", sep="\t", index=False)
pd.set_option("display.width", 200)
print(R.groupby(["model", "resource"]).agg(n=("source", "size"), fdr01=("padj", lambda x: (x < 0.1).sum())))
print(R[R.padj < 0.1].to_string())

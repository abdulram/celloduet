import os, gzip
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
REPO = os.path.dirname(ROOT)
SG = os.path.join(REPO, "sorted_glia_55ZS67")
MATRIX = os.path.join(SG, "data/55ZS67-expression-matrix.tsv.gz")
CD11B = ["55ZS67_1", "55ZS67_2", "55ZS67_3", "55ZS67_4", "55ZS67_5", "55ZS67_6"]
ACSA2 = ["55ZS67_7", "55ZS67_8", "55ZS67_9", "55ZS67_10", "55ZS67_11", "55ZS67_12"]
GROUP = {s: ("NTC" if i < 3 else "Spp1") for i, s in enumerate(CD11B)}
GROUP.update({s: ("NTC" if i < 3 else "Spp1") for i, s in enumerate(ACSA2)})
SEED = 20261201
COL = {"NTC": "#4C72B0", "Spp1": "#DD8452"}


def P(*a):
    p = os.path.join(ROOT, *a)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    return p


def load_matrix():
    d = pd.read_csv(MATRIX, sep="\t")
    d = d[~d.gene_id.str.startswith("ERCC")].set_index("gene_id")
    ann = d[["gene_name", "gene_biotype"]].copy()
    cnt = d[[c for c in d.columns if c.endswith("_count")]].copy()
    cnt.columns = [c[:-6] for c in cnt.columns]
    cpm = d[[c for c in d.columns if c.endswith("_cpm")]].copy()
    cpm.columns = [c[:-4] for c in cpm.columns]
    return ann, cnt, cpm


def load_sets(path=None, min_size=1):
    path = path or os.path.join(ROOT, "gene_sets/hypothesis_gene_sets_long.tsv")
    d = pd.read_csv(path, sep="\t")
    d = d[d.ensembl_gene_id.notna() & (d.ensembl_gene_id != "")]
    return {m: list(dict.fromkeys(g.ensembl_gene_id)) for m, g in d.groupby("module", sort=False)}


def savefig(fig, name):
    fig.savefig(P("figures", name + ".pdf"), bbox_inches="tight")
    fig.savefig(P("figures", name + ".png"), dpi=200, bbox_inches="tight")

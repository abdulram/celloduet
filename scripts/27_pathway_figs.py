"""Phase 4 figures: (a) curated-signature NES heatmap across models, (b) Hallmark GSEA NES heatmap, (c) decoupler PROGENy scores.
Asterisk = FDR < 0.1. Each figure is saved as PDF+PNG with its data table."""
import pathlib, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
root = pathlib.Path(__file__).resolve().parents[1]; tab = root / "results/tables"; fig = root / "results/figures"
MODELS = ["microglia_bothregions", "BAM_bothregions", "interaction_bothregions", "microglia_hippocampus", "BAM_hippocampus", "interaction_hippocampus"]
sun = pd.read_csv(root / "resources/signatures/sun2023_state_labels.tsv", sep="\t").set_index("state")["label"]
olah = pd.read_csv(root / "resources/signatures/olah2020_cluster_labels.tsv", sep="\t").set_index("cluster")["label"]
def nice(p):
    if p.startswith("Sun2023_"): s = p.split("_")[1]; return f"Sun23 {s} {sun.get(s, '')}"
    if p.startswith("Olah2020_cluster"): c = int(p.split("cluster")[1].split("_")[0]); return f"Olah20 c{c} {olah.get(c, '')}"[:48]
    return p.replace("_Srinivasan2020", " (Srinivasan20)").replace("_Krasemann2017", " (Krasemann17)").replace("KerenShaul2017_DAM_TableS2", "DAM overall (Keren-Shaul17)")
def heat(df, val, q, title, name, w=9):
    M = df.pivot_table(index="label", columns="model", values=val).reindex(columns=[m for m in MODELS if m in df.model.unique()])
    M = M.loc[M.iloc[:, 0].fillna(0).sort_values().index]
    Q = df.pivot_table(index="label", columns="model", values=q).reindex(index=M.index, columns=M.columns)
    long = M.stack().rename(val).to_frame().join(Q.stack().rename(q)).reset_index()
    long.to_csv(tab / f"{name}.tsv", sep="\t", index=False)
    v = np.nanmax(np.abs(M.values)); f, ax = plt.subplots(figsize=(w, 0.32 * len(M) + 2))
    im = ax.imshow(M.values, cmap="RdBu_r", vmin=-v, vmax=v, aspect="auto")
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            if Q.values[i, j] < 0.1: ax.text(j, i, "*", ha="center", va="center", fontsize=11)
            if np.isnan(M.values[i, j]): ax.text(j, i, "n/a", ha="center", va="center", fontsize=6, color="grey")
    ax.set_xticks(range(M.shape[1]), [c.replace("_", "\n") for c in M.columns], fontsize=7); ax.set_yticks(range(M.shape[0]), M.index, fontsize=7)
    plt.colorbar(im, ax=ax, label=val, shrink=0.5); ax.set_title(title, fontsize=9); f.tight_layout()
    for e in ["pdf", "png"]: f.savefig(fig / f"{name}.{e}", dpi=200)
    plt.close(f)
s = pd.read_csv(tab / "signatures/signature_gsea.tsv", sep="\t"); s = s[~s.pathway.str.contains("top50")]; s["label"] = s.pathway.map(nice)
heat(s, "NES", "padj", "Curated signatures, fgsea on AD vs NCI moderated t (* FDR<0.1)", "04_signature_nes")
g = pd.read_csv(tab / "gsea/gsea_all.tsv", sep="\t"); g = g[g.collection == "HALLMARK"]
keep = g[g.padj < 0.25].pathway.unique(); g = g[g.pathway.isin(keep)]; g["label"] = g.pathway.str.replace("HALLMARK_", "")
heat(g, "NES", "padj", "Hallmark GSEA (sets with FDR<0.25 in any model; * FDR<0.1)", "04_hallmark_nes")
d = pd.read_csv(tab / "decoupler/decoupler_all.tsv", sep="\t"); d = d[d.resource == "PROGENy"]; d["label"] = d.source
heat(d, "score", "padj", "PROGENy pathway activity (decoupler ULM on moderated t; * FDR<0.1)", "04_progeny_scores")
print("ok")

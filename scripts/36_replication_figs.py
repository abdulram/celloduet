"""Phase 7 figure: program-level replication. NES (Hallmark stress programs + Sun 2023 states + HAM) in Yang (both regions) vs SEA-AD
(binary AD vs CTRL and ADNC trend, base covariates), per model. * = FDR<0.1 (BH within model x family in each cohort).
Output results/figures/07_replication_programs.{pdf,png}, results/tables/07_replication_programs.tsv"""
import pathlib, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
root = pathlib.Path(__file__).resolve().parents[1]; tab = root / "results/tables"; fig = root / "results/figures"
sun = pd.read_csv(root / "resources/signatures/sun2023_state_labels.tsv", sep="\t").set_index("state")["label"]
sel = ["HALLMARK_HYPOXIA", "HALLMARK_TNFA_SIGNALING_VIA_NFKB", "HALLMARK_INTERFERON_GAMMA_RESPONSE", "HAM_up_Srinivasan2020"] + [f"Sun2023_{s}_markers" for s in ["MG0", "MG2", "MG4", "MG5", "MG6", "MG7", "MG10"]]
def lab(p): return f"Sun {p.split('_')[1]} {sun[p.split('_')[1]]}" if p.startswith("Sun") else p.replace("HALLMARK_", "").replace("_Srinivasan2020", " (HAM)")
y1 = pd.read_csv(tab / "gsea/gsea_all.tsv", sep="\t"); y2 = pd.read_csv(tab / "signatures/signature_gsea.tsv", sep="\t")
Y = pd.concat([y1[y1.model.str.endswith("bothregions")][["pathway", "model", "NES", "padj"]], y2[y2.model.str.endswith("bothregions")][["pathway", "model", "NES", "padj"]]])
Y["celltype"] = Y.model.str.replace("_bothregions", ""); Y["cohort"] = "Yang (AD vs NCI)"
S = pd.read_csv(tab / "07_seaad_gsea.tsv", sep="\t"); S = S[S.covset == "base"].copy()
S["celltype"] = S.model.str.replace("_binary", "").str.replace("_adnc", ""); S["cohort"] = np.where(S.model.str.endswith("binary"), "SEA-AD (AD vs CTRL)", "SEA-AD (ADNC trend)")
A = pd.concat([Y, S[["pathway", "model", "NES", "padj", "celltype", "cohort"]]]); A = A[A.pathway.isin(sel)]
A["label"] = A.pathway.map(lab); A.to_csv(tab / "07_replication_programs.tsv", sep="\t", index=False)
cohorts = ["Yang (AD vs NCI)", "SEA-AD (AD vs CTRL)", "SEA-AD (ADNC trend)"]; cols = ["#444444", "#c0392b", "#f39c12"]
f, axs = plt.subplots(1, 3, figsize=(15, 5.5), sharey=True)
labels = [lab(p) for p in sel]
for ax, ct in zip(axs, ["microglia", "BAM", "interaction"]):
    for j, (co, c) in enumerate(zip(cohorts, cols)):
        v = A[(A.celltype == ct) & (A.cohort == co)].set_index("label").reindex(labels)
        y = np.arange(len(labels)) + (j - 1) * 0.26
        ax.barh(y, v.NES.fillna(0), height=0.25, color=c, label=co)
        for yy, (nes, q) in zip(y, zip(v.NES, v.padj)):
            if pd.notna(q) and q < 0.1: ax.text(nes + (0.08 if nes > 0 else -0.08), yy, "*", va="center", ha="left" if nes > 0 else "right", fontsize=8)
            if pd.isna(nes): ax.text(0.05, yy, "n/t", va="center", fontsize=6, color="grey")
    ax.axvline(0, c="k", lw=.5); ax.set_title(ct + (" (BAM vs microglia AD effect)" if ct == "interaction" else ""), fontsize=10); ax.set_xlabel("NES")
axs[0].set_yticks(range(len(labels)), labels, fontsize=8); axs[0].invert_yaxis(); axs[2].legend(fontsize=7, loc="lower right")
f.suptitle("Program-level replication in SEA-AD MTG (* FDR<0.1; n/t = not testable)", fontsize=11); f.tight_layout()
for e in ["pdf", "png"]: f.savefig(fig / f"07_replication_programs.{e}", dpi=200)
print("ok")

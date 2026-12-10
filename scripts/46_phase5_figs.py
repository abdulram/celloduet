"""Phase 5 figures: (a) Hallmark stress programs across all cell types (NES; * FDR<0.1); (b) receiver comparison: receptor AD-vs-NCI t in microglia vs BAM
for ligand-receptor routes shared by both receivers (LIANA consensus), coloured by receptor interaction FDR; (c) changed LR pairs (descriptive screen)."""
import pathlib, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
root = pathlib.Path(__file__).resolve().parents[1]; tab = root / "results/tables"; fig = root / "results/figures"
d = pd.read_csv(tab / "05_hallmark_all_celltypes.tsv", sep="\t"); d = d[d.model == "bothregions"]
sel = ["HALLMARK_HYPOXIA", "HALLMARK_TNFA_SIGNALING_VIA_NFKB", "HALLMARK_INTERFERON_GAMMA_RESPONSE", "HALLMARK_MTORC1_SIGNALING", "HALLMARK_GLYCOLYSIS", "HALLMARK_INFLAMMATORY_RESPONSE", "HALLMARK_UNFOLDED_PROTEIN_RESPONSE"]
order = ["microglia", "BAM", "endothelial", "mural", "fibroblast", "astrocyte", "oligodendrocyte", "OPC", "neuron"]
M = d[d.pathway.isin(sel)].pivot(index="pathway", columns="celltype", values="NES").reindex(index=sel, columns=order)
Q = d[d.pathway.isin(sel)].pivot(index="pathway", columns="celltype", values="padj").reindex(index=sel, columns=order)
M.stack().rename("NES").to_frame().join(Q.stack().rename("padj")).reset_index().to_csv(tab / "05_stress_programs_all_celltypes.tsv", sep="\t", index=False)
f, ax = plt.subplots(figsize=(8, 3.6)); im = ax.imshow(M.values, cmap="RdBu_r", vmin=-3.3, vmax=3.3, aspect="auto")
for i in range(M.shape[0]):
    for j in range(M.shape[1]):
        ax.text(j, i, "n/a" if np.isnan(M.values[i, j]) else ("*" if Q.values[i, j] < 0.1 else ""), ha="center", va="center", fontsize=8 if np.isnan(M.values[i, j]) else 11, color="grey" if np.isnan(M.values[i, j]) else "k")
ax.set_xticks(range(len(order)), order, rotation=35, ha="right", fontsize=8); ax.set_yticks(range(len(sel)), [s.replace("HALLMARK_", "") for s in sel], fontsize=8)
plt.colorbar(im, ax=ax, label="NES (AD vs NCI)"); ax.set_title("Stress programs are AD-down in every cell type (both regions; * FDR<0.1)", fontsize=9); f.tight_layout()
for e in ["pdf", "png"]: f.savefig(fig / f"05_stress_programs_all_celltypes.{e}", dpi=200)
plt.close(f)
C = pd.read_csv(tab / "05_liana_receiver_comparison.tsv", sep="\t").drop_duplicates("receptor_complex")
C[["receptor_complex", "receptor_t_mg", "receptor_t_bam", "receptor_interaction_t", "receptor_interaction_FDR"]].to_csv(tab / "05_receiver_scatter_data.tsv", sep="\t", index=False)
f, ax = plt.subplots(figsize=(5.5, 5)); hit = C.receptor_interaction_FDR < 0.25
ax.scatter(C.receptor_t_mg, C.receptor_t_bam, s=12, c="lightgrey"); ax.scatter(C.receptor_t_mg[hit], C.receptor_t_bam[hit], s=25, c="#c0392b")
for _, r in C[hit | (C[["receptor_t_mg", "receptor_t_bam"]].abs().max(1) > 3)].iterrows(): ax.annotate(r.receptor_complex, (r.receptor_t_mg, r.receptor_t_bam), fontsize=7)
ax.axhline(0, c="k", lw=.5); ax.axvline(0, c="k", lw=.5); ax.plot([-6, 6], [-6, 6], ":", c="grey")
ax.set_xlabel("receptor t, microglia (AD vs NCI)"); ax.set_ylabel("receptor t, BAM (AD vs NCI)")
ax.set_title(f"Receptors on shared LR routes (n={len(C)}); red: interaction FDR<0.25", fontsize=9); f.tight_layout()
for e in ["pdf", "png"]: f.savefig(fig / f"05_receiver_comparison.{e}", dpi=200)
plt.close(f)
R = pd.read_csv(tab / "05_liana_differential.tsv", sep="\t"); R = R[R.changed].sort_values("interaction_t")
R["pair"] = R.source + " → " + R.target + ": " + R.ligand_complex + " → " + R.receptor_complex
R[["pair", "ligand_t", "receptor_t", "interaction_t", "ligand_P", "receptor_P", "specificity_rank"]].to_csv(tab / "05_changed_lr_pairs.tsv", sep="\t", index=False)
f, ax = plt.subplots(figsize=(7, 0.3 * len(R) + 1.2)); ax.barh(range(len(R)), R.interaction_t, color=np.where(R.interaction_t > 0, "#c0392b", "#2c7fb8"))
ax.set_yticks(range(len(R)), R.pair, fontsize=7); ax.axvline(0, c="k", lw=.5); ax.set_xlabel("mean(ligand t, receptor t), AD vs NCI")
ax.set_title("LR pairs with ligand and receptor both P<0.05, same sign (descriptive, uncorrected)", fontsize=8); f.tight_layout()
for e in ["pdf", "png"]: f.savefig(fig / f"05_changed_lr_pairs.{e}", dpi=200)
print("ok")

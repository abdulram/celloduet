"""Summary figure (one page): the project's main results.
A  microglia vs BAM AD logFC (Yang, both regions), classes from the interaction test
B  observed microglia-BAM correlation vs donor-shuffled permutation null
C  Hallmark hypoxia / TNFa-NFkB NES across all Yang cell types and SEA-AD microglia/BAM (the 'stress-down' shift is not AD-specific)
D  BAM-vs-microglia interaction NES for Sun 2023 programs: Yang vs SEA-AD (binary, ADNC trend)
E  gene-level replication of divergent genes: Yang interaction logFC vs SEA-AD interaction logFC (binary)
F  BAM identity convergence: Spearman of BAM AD logFC with an INDEPENDENT baseline BAM-microglia axis
Palette validated with the dataviz skill validator (cohorts: #257de0 / #f47230 / #00b894; classes #6a4ce2 / #f47230).
Outputs results/figures/00_summary.{pdf,png}; results/tables/00_summary_panel*.tsv"""
import pathlib, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
root = pathlib.Path(__file__).resolve().parents[1]; tab = root / "results/tables"; fig = root / "results/figures"
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
YANG, SB, SA = "#257de0", "#f47230", "#00b894"; CONC, DIV = "#6a4ce2", "#f47230"
plt.rcParams.update({"font.size": 8, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.titlesize": 9, "axes.titleweight": "bold", "axes.titlelocation": "left"})
f = plt.figure(figsize=(15, 9.2)); gs = f.add_gridspec(2, 3, hspace=0.42, wspace=0.34)
# A
ax = f.add_subplot(gs[0, 0]); c = pd.read_csv(tab / "03_gene_classes.tsv", sep="\t")
c["grp"] = np.select([c["class"].isin(["concordant_up", "concordant_down"]), c["class"].isin(["BAM_specific", "interaction_other"])], ["concordant", "divergent"], "other")
o = c[c.grp == "other"]; ax.scatter(o.logFC_mg, o.logFC_bam, s=5, c="#c8c8c8", lw=0, label=f"other tested genes ({len(o)})")
for g, col in [("concordant", CONC), ("divergent", DIV)]:
    d = c[c.grp == g]; ax.scatter(d.logFC_mg, d.logFC_bam, s=26, c=col, edgecolor="white", lw=0.8, label=f"{g} ({len(d)})", zorder=3)
for gname in ["APOE", "HDAC9", "HIF1A", "F13A1", "ACSL1", "PSD3", "RAB31", "AGFG1", "RNF149", "MGAT4A"]:
    r = c[c.gene == gname].iloc[0]; left = gname in ("RAB31", "MGAT4A", "HIF1A")
    ax.annotate(gname, (r.logFC_mg, r.logFC_bam), xytext=(-4 if left else 4, 2), textcoords="offset points", fontsize=7, color=INK, ha="right" if left else "left")
ax.axhline(0, c=GRID, lw=1, zorder=0); ax.axvline(0, c=GRID, lw=1, zorder=0); ax.plot([-2.5, 2.5], [-2.5, 2.5], ls=":", c=INK2, lw=0.8)
ax.set_xlim(-2.5, 2.2); ax.set_ylim(-2.7, 2.2); ax.set_xlabel("microglia log2FC, AD vs NCI"); ax.set_ylabel("BAM log2FC, AD vs NCI")
ax.set_title("A  Same direction, larger in BAMs (Yang, 918 genes)"); ax.legend(frameon=False, fontsize=7, loc="upper left")
ax.text(0.98, 0.02, "divergent = significant celltype × diagnosis\ninteraction; none discordant or microglia-only", transform=ax.transAxes, ha="right", va="bottom", fontsize=6.5, color=INK2)
c[["gene", "class", "grp", "logFC_mg", "logFC_bam", "FDR_int"]].to_csv(tab / "00_summary_panelA.tsv", sep="\t", index=False)
# B
ax = f.add_subplot(gs[0, 1]); nd = pd.read_csv(tab / "03_global_concordance_null_draws.tsv.gz", sep="\t"); gc = pd.read_csv(tab / "03_global_concordance.tsv", sep="\t").set_index("statistic")
ax.hist(nd.spearman_lfc, bins=30, color="#c8c8c8", edgecolor="white", lw=0.6)
obs = gc.loc["spearman_lfc", "observed"]; ax.axvline(obs, c=INK, lw=2)
ax.text(obs - 0.01, ax.get_ylim()[1] * 0.97, f"observed ρ = {obs:.2f}\n  perm. p = {gc.loc['spearman_lfc','perm_p_one_sided']:.3f}", fontsize=7.5, color=INK, va="top", ha="right", bbox=dict(fc="white", ec="none", pad=1))
ax.text(gc.loc["spearman_lfc", "null_mean"], ax.get_ylim()[1] * 0.45, f"null mean {gc.loc['spearman_lfc','null_mean']:.2f}\n(diagnosis shuffled\nacross donors)", ha="center", fontsize=7, color=INK2)
ax.set_xlabel("Spearman ρ, microglia vs BAM log2FC"); ax.set_ylabel("permutations (n = 500)")
ax.set_title("B  Most of that similarity is shared-donor variation")
nd.assign(observed=obs).to_csv(tab / "00_summary_panelB.tsv", sep="\t", index=False)
# C
ax = f.add_subplot(gs[0, 2]); h = pd.read_csv(tab / "05_hallmark_all_celltypes.tsv", sep="\t"); h = h[h.model == "bothregions"]
s = pd.read_csv(tab / "07_seaad_gsea.tsv", sep="\t"); s = s[(s.covset == "base") & s.model.isin(["microglia_binary", "BAM_binary"])]
order = ["neuron", "OPC", "oligodendrocyte", "astrocyte", "fibroblast", "mural", "endothelial", "BAM", "microglia"]
rows = []
for i, ct in enumerate(order):
    for p, mk in [("HALLMARK_HYPOXIA", "o"), ("HALLMARK_TNFA_SIGNALING_VIA_NFKB", "s")]:
        r = h[(h.celltype == ct) & (h.pathway == p)]
        if len(r): ax.scatter(r.NES, i, marker=mk, s=40, c=YANG, edgecolor="white", lw=0.8, zorder=3); rows.append(dict(cohort="Yang", celltype=ct, pathway=p, NES=r.NES.iloc[0], padj=r.padj.iloc[0]))
for j, ct in enumerate(["BAM", "microglia"]):
    for p, mk in [("HALLMARK_HYPOXIA", "o"), ("HALLMARK_TNFA_SIGNALING_VIA_NFKB", "s")]:
        r = s[(s.model == f"{ct}_binary") & (s.pathway == p)]
        if len(r): ax.scatter(r.NES, len(order) + 0.6 + j, marker=mk, s=40, c=SB, edgecolor="white", lw=0.8, zorder=3); rows.append(dict(cohort="SEA-AD", celltype=ct, pathway=p, NES=r.NES.iloc[0], padj=r.padj.iloc[0]))
ax.axvline(0, c=INK2, lw=0.8); ax.axhline(len(order) - 0.2, c=GRID, lw=1)
ax.set_yticks(list(range(len(order))) + [len(order) + 0.6, len(order) + 1.6], [f"Yang {x}" for x in order] + ["SEA-AD BAM", "SEA-AD microglia"])
for t in ax.get_yticklabels(): t.set_color(INK)
ax.scatter([], [], marker="o", c=INK2, label="hypoxia"); ax.scatter([], [], marker="s", c=INK2, label="TNFα→NF-κB"); ax.legend(frameon=False, fontsize=7, loc="lower right")
ax.set_xlabel("NES, AD vs control  (← lower in AD | higher in AD →)"); ax.set_xlim(-3.6, 3.6)
ax.set_title("C  Yang 'stress-down in AD' is in every cell type\n     and reverses in SEA-AD → not an AD effect")
pd.DataFrame(rows).to_csv(tab / "00_summary_panelC.tsv", sep="\t", index=False)
# D
ax = f.add_subplot(gs[1, 0]); A = pd.read_csv(tab / "07_replication_programs.tsv", sep="\t"); A = A[A.celltype == "interaction"]
progs = [("Sun2023_MG0_markers", "MG0 homeostatic"), ("Sun2023_MG10_markers", "MG10 inflammatory III"), ("Sun2023_MG7_markers", "MG7 glycolytic"), ("Sun2023_MG4_markers", "MG4 lipid-processing"), ("Sun2023_MG5_markers", "MG5 phagocytic")]
for k, (co, col, lab) in enumerate([("Yang (AD vs NCI)", YANG, "Yang"), ("SEA-AD (AD vs CTRL)", SB, "SEA-AD AD vs CTRL"), ("SEA-AD (ADNC trend)", SA, "SEA-AD ADNC trend")]):
    for i, (p, _) in enumerate(progs):
        r = A[(A.pathway == p) & (A.cohort == co)]
        if len(r): ax.barh(i + (k - 1) * 0.26, r.NES.iloc[0], height=0.24, color=col, label=lab if i == 0 else None)
ax.axvline(0, c=INK2, lw=0.8); ax.set_yticks(range(len(progs)), [b for _, b in progs]); ax.invert_yaxis()
for t in ax.get_yticklabels(): t.set_color(INK)
ax.set_xlabel("interaction NES  (← stronger in microglia | stronger in BAM →)"); ax.legend(frameon=False, fontsize=7, loc="lower right")
ax.set_title("D  Replicated: BAMs shed inflammatory/glycolytic programs,\n     microglia gain lipid/phagocytic programs (all FDR<0.1)")
A[A.pathway.isin([p for p, _ in progs])].to_csv(tab / "00_summary_panelD.tsv", sep="\t", index=False)
# E
ax = f.add_subplot(gs[1, 1]); Y = pd.read_csv(tab / "DE_interaction_bothregions.tsv", sep="\t").drop_duplicates("gene").set_index("gene")
S = pd.read_csv(tab / "seaad/base/DE_interaction_binary.tsv", sep="\t").set_index("gene"); Sa = pd.read_csv(tab / "seaad/base/DE_interaction_adnc.tsv", sep="\t").set_index("gene")
genes = ["PSD3", "RNF149", "RAB31", "AGFG1", "ZFAND3", "MGAT4A", "ACSL1", "PPARG", "APOE", "ABCA1", "CSF1R"]
E = pd.DataFrame({"yang_int_logFC": Y.logFC.reindex(genes), "yang_int_P": Y.P.reindex(genes), "seaad_int_logFC_binary": S.logFC.reindex(genes), "seaad_int_P_binary": S.P.reindex(genes),
                  "seaad_int_logFC_adnc": Sa.logFC.reindex(genes), "seaad_int_P_adnc": Sa.P.reindex(genes)})
E["replicated"] = (np.sign(E.yang_int_logFC) == np.sign(E.seaad_int_logFC_binary)) & ((E.seaad_int_P_binary < 0.05) | ((E.seaad_int_P_adnc < 0.05) & (np.sign(E.seaad_int_logFC_adnc) == np.sign(E.yang_int_logFC))))
E = E.dropna(subset=["yang_int_logFC"])
for g, r in E.iterrows():
    col = YANG if r.replicated else "#c8c8c8"
    ax.scatter(r.yang_int_logFC, r.seaad_int_logFC_binary, s=44, c=col, edgecolor="white", lw=0.8, zorder=3)
    ax.annotate(g + (" ✓" if r.replicated else ""), (r.yang_int_logFC, r.seaad_int_logFC_binary), xytext=(5, -3), textcoords="offset points", fontsize=7.5, color=INK if r.replicated else INK2)
ax.axhline(0, c=GRID, lw=1, zorder=0); ax.axvline(0, c=GRID, lw=1, zorder=0)
ax.set_xlabel("Yang interaction log2FC (BAM − microglia AD effect)"); ax.set_ylabel("SEA-AD interaction log2FC (AD vs CTRL)")
ax.set_title("E  Gene level: some divergent genes replicate\n     (✓ = same sign, P<0.05 in SEA-AD)")
ax.text(0.02, 0.98, "PPARG not testable in Yang interaction\n(below BAM expression filter)", transform=ax.transAxes, fontsize=6.5, color=INK2, va="top")
E.to_csv(tab / "00_summary_panelE.tsv", sep="\t")
# F
ax = f.add_subplot(gs[1, 2]); I = pd.read_csv(tab / "07_seaad_identity.tsv", sep="\t")
pick = [("YANG BAM both-region logFC vs SEA-AD baseline BAM-MG (CTRL)", "Yang BAMs", YANG),
        ("SEA-AD BAM binary logFC vs SEA-AD INDEPENDENT baseline (non-contrast donors, n=19)", "SEA-AD BAMs", SB)]
vals = []
for i, (t, lab, col) in enumerate(pick):
    r = I[I.test == t].iloc[0]; ax.barh(i, r.rho, height=0.4, color=col); vals.append(dict(label=lab, test=t, rho=r.rho, p=r.p))
    ax.text(r.rho + (-0.01 if r.rho < 0 else 0.01), i, f"ρ = {r.rho:.2f}", va="center", ha="right" if r.rho < 0 else "left", fontsize=8, color=INK)
ax.axvline(0, c=INK2, lw=0.8); ax.set_yticks([0, 1], [p[1] for p in pick]); ax.invert_yaxis(); ax.set_xlim(-0.6, 0.2)
for t in ax.get_yticklabels(): t.set_color(INK)
ax.set_xlabel("Spearman ρ: BAM AD log2FC vs baseline BAM−microglia difference\n(negative = BAMs become more microglia-like in AD)")
ax.set_title("F  Not replicated: broad BAM→microglia\n     convergence (independent baselines)")
pd.DataFrame(vals).to_csv(tab / "00_summary_panelF.tsv", sep="\t", index=False)
f.suptitle("BAMs vs microglia in Alzheimer's disease — Yang et al. 2022 VINE-seq (17 donors) with SEA-AD MTG validation (82 donors)", fontsize=11, fontweight="bold", x=0.01, ha="left", color=INK)
f.text(0.01, 0.005, "Donor-level pseudobulk, limma-voom; BH FDR within model × collection. Yang: both regions, donor-blocked. SEA-AD: Micro-PVM_1 = BAM; covariates sex, age, PMI, multiome fraction. Source tables: results/tables/00_summary_panel*.tsv",
       fontsize=6.5, color=INK2)
for e in ["pdf", "png"]: f.savefig(fig / f"00_summary.{e}", dpi=200, bbox_inches="tight")
print(E.round(3).to_string())

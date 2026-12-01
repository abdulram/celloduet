"""Domain tables: proximal SPP1 partners, SPP1 interaction evidence, lipid modules, amyloid-handling models,
microglial states (incl. Spp1-removed sensitivity and DAM-component uncoupling), TF-footprint activity (ULM),
published-signature concordance, shared leading-edge genes."""
import json, os, sys
import numpy as np, pandas as pd
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *

de = pd.read_csv(P("results/differential_expression/complete_differential_expression.tsv"), sep="\t")
de = de[de.stat.notna()].copy()
ann, cnt, cpm = load_matrix()
HE = pd.read_csv(P("results/hypothesis_enrichment/hypothesis_enrichment.tsv"), sep="\t").set_index("module")
gsea = pd.read_csv(P("results/global_enrichment/global_pathway_enrichment.tsv"), sep="\t")
sym2id = dict(zip(ann.gene_name, ann.index))
dd = de.set_index("gene_id")
KEYCOLS = ["gsea_NES", "gsea_p", "gsea_FDR_family", "gsea_NES_intrinsic", "gsea_p_intrinsic", "camera_direction", "camera_p", "fry_p", "roast_p",
           "consensus_direction", "n_methods_p05", "mean_log2FC", "frac_genes_down", "top_genes", "evidence_class", "n_tested"]

def gene_row(g):
    gid = sym2id.get(g)
    r = dict(gene=g, gene_id=gid)
    if gid is None:
        r["note"] = "not in annotation"; return r
    r.update({f"cpm_{s}": cpm.loc[gid, s] for s in CD11B})
    r["NTC_mean_cpm"] = cpm.loc[gid, CD11B[:3]].mean(); r["Spp1_mean_cpm"] = cpm.loc[gid, CD11B[3:]].mean()
    if gid in dd.index:
        x = dd.loc[gid]
        r.update(baseMean=x.baseMean, log2FC=x.log2FC, lfcSE=x.lfcSE, CI95_low=x.CI95_low, CI95_high=x.CI95_high, pvalue=x.pvalue, padj=x.padj,
                 carryadj_log2FC=x.carryadj_log2FC, loo_sign_consistent=x.loo_sign_consistent, microglia_intrinsic=x.microglia_intrinsic)
    else:
        r["note"] = "below expression filter (not tested)"
    return r

# ------------------------------------------------------------------ interaction evidence (curated)
V = "verify (literature servers unreachable)"
EV = [
 # partner, form, interaction_type, documented?, context, CNS/microglia?, mechanism direction established?, reference
 ("ITGAV;ITGB3", "extracellular", "direct receptor binding (RGD)", "documented", "macrophages, osteoclasts, tumour cells", "not established in AD microglia", "yes (ligand->receptor)", "Lin et al. Int Immunol 2023 review; " + V, "H1,H4"),
 ("ITGAV;ITGB5", "extracellular", "direct receptor binding (RGD)", "documented", "non-CNS cells", "not established in microglia", "yes", "Lin et al. 2023; " + V, "H4"),
 ("ITGAV;ITGB1", "extracellular", "direct receptor binding (RGD)", "documented", "non-CNS cells", "not established in microglia", "yes", "Lin et al. 2023; " + V, "H4"),
 ("ITGA5;ITGB1", "extracellular", "direct receptor binding", "documented", "non-CNS cells", "not established in microglia", "yes", "Lin et al. 2023; " + V, "H4"),
 ("ITGA4;ITGB1", "extracellular", "direct binding (SVVYGLR, thrombin-cleaved N-fragment)", "documented", "leukocytes", "not established in microglia", "yes", "Lin et al. 2023; " + V, "H4"),
 ("ITGA4;ITGB7", "extracellular", "direct binding", "documented", "leukocytes", "not established in microglia", "yes", "Lin et al. 2023; " + V, "H4"),
 ("ITGA9;ITGB1", "extracellular", "direct binding (SVVYGLR)", "documented", "leukocytes / neutrophils", "not established in microglia", "yes", "Lin et al. 2023; " + V, "H4"),
 ("CD44", "extracellular", "direct receptor binding (variant isoforms, v6/v7)", "documented", "T cells, tumour cells", "not established in microglia", "yes", "Weber et al. Science 1996; " + V, "H4,H7"),
 ("MYD88", "intracellular", "physical association (iOPN-MyD88, TLR9 signalling)", "documented", "plasmacytoid dendritic cells", "not established in CNS", "iOPN promotes TLR9-IFN-alpha in pDC", "Shinohara et al. Nat Immunol 2006; " + V, "H5"),
 ("IRAK1", "intracellular", "reported association in TLR complexes", "reported (brief)", "non-CNS myeloid", "not established in CNS", "unclear", "Lin et al. 2023 review (as listed in brief); " + V, "H5"),
 ("TRAF2", "intracellular", "reported association", "reported (brief)", "non-CNS", "not established in CNS", "unclear", "Lin et al. 2023 review (as listed in brief); " + V, "H5"),
 ("TRAF3", "intracellular", "physical association stabilising TRAF3 in antiviral signalling", "documented", "macrophage / antiviral models", "not established in CNS", "iOPN stabilises TRAF3 -> IFN-beta", "Zhao et al. Sci Rep 2016; " + V, "H6"),
 ("SYK", "intracellular", "reported in TLR2/Dectin-1 signalling complex", "reported", "macrophages (antifungal)", "not established in CNS", "unclear", "Inoue et al. J Immunol 2011; " + V, "H1"),
 ("CLEC7A;TLR2;MRC1", "intracellular", "iOPN as component of Dectin-1/TLR2/mannose-receptor signalling", "reported", "macrophages (antifungal)", "not established in CNS", "unclear", "Inoue et al. J Immunol 2011; " + V, "H1"),
 ("PIK3R1 (p85a)", "intracellular", "physical association p85a-iOPN", "documented", "follicular helper / regulatory T cells", "not established in CNS", "p85a-iOPN sustains BCL6", "Leavenworth et al. Nat Immunol 2015; " + V, "H1,H9"),
 ("BCL6", "intracellular", "iOPN protects BCL6 from degradation", "documented", "Tfh / Treg cells", "not established in CNS", "yes in T cells", "Leavenworth et al. Nat Immunol 2015; " + V, "H9"),
 ("VIM", "intracellular", "reported association", "reported (brief)", "non-CNS", "not established in CNS", "unclear", "Lin et al. 2023 review (as listed in brief); " + V, "H9"),
 ("CD44-ERM", "intracellular", "iOPN in CD44-ERM complex at migrating cell front", "documented", "fibroblasts/macrophages", "not established in CNS", "promotes migration", "Zohar et al. J Cell Physiol 2000; " + V, "H4"),
 ("EPAS1 (HIF2a)", "intracellular", "reported association", "reported (brief)", "non-CNS", "not established in CNS", "unclear", "Brief section 2; " + V, "H8"),
 ("TP53", "intracellular", "reported nuclear association", "reported (brief)", "non-CNS", "not established in CNS", "unclear", "Brief section 2; " + V, "H9"),
 ("thrombin (F2) / MMP3 / MMP7", "extracellular", "proteolytic cleavage of SPP1 exposing SVVYGLR", "documented", "multiple tissues", "not established in AD brain", "cleavage -> altered integrin selectivity", "Agnihotri et al. J Biol Chem 2001; " + V, "H7"),
 ("TREM2", "hypothesis", "convergence on SYK / ITAM signalling (no direct binding)", "hypothetical", "-", "-", "no", "Brief H1 (do not assume binding)", "H1"),
 ("MFGE8 (via ITGAV;ITGB3/B5)", "hypothesis", "competition for alphaV integrins", "hypothetical", "-", "-", "no", "Brief H4 (untested)", "H4"),
 ("CH25H / 25-HC", "hypothesis", "iOPN-TRAF3-IRF-IFNAR-CH25H chain", "hypothetical", "-", "-", "no", "Brief H6", "H6"),
]
rna_partner = {"ITGAV;ITGB3": ["Itgav", "Itgb3"], "ITGAV;ITGB5": ["Itgav", "Itgb5"], "ITGAV;ITGB1": ["Itgav", "Itgb1"], "ITGA5;ITGB1": ["Itga5", "Itgb1"],
               "ITGA4;ITGB1": ["Itga4", "Itgb1"], "ITGA4;ITGB7": ["Itga4", "Itgb7"], "ITGA9;ITGB1": ["Itga9", "Itgb1"], "CD44": ["Cd44"], "MYD88": ["Myd88"],
               "IRAK1": ["Irak1"], "TRAF2": ["Traf2"], "TRAF3": ["Traf3"], "SYK": ["Syk"], "CLEC7A;TLR2;MRC1": ["Clec7a", "Tlr2", "Mrc1"], "PIK3R1 (p85a)": ["Pik3r1"],
               "BCL6": ["Bcl6"], "VIM": ["Vim"], "CD44-ERM": ["Cd44", "Ezr", "Msn"], "EPAS1 (HIF2a)": ["Epas1"], "TP53": ["Trp53"], "thrombin (F2) / MMP3 / MMP7": ["F2", "Mmp3", "Mmp7"],
               "TREM2": ["Trem2", "Syk"], "MFGE8 (via ITGAV;ITGB3/B5)": ["Mfge8", "Itgav", "Itgb3", "Itgb5"], "CH25H / 25-HC": ["Traf3", "Irf7", "Ifnar1", "Ch25h"]}
erow = []
for e in EV:
    genes = rna_partner[e[0]]
    gr = [gene_row(g) for g in genes]
    s = "; ".join(f"{r['gene']}: {r.get('log2FC', np.nan):+.2f} (padj {r.get('padj', np.nan):.2g}, NTC {r.get('NTC_mean_cpm', np.nan):.0f} CPM)" if "log2FC" in r
                  else f"{r['gene']}: {r.get('note','')} (NTC {r.get('NTC_mean_cpm', 0):.1f} CPM)" for r in gr)
    erow.append(dict(spp1_partner=e[0], spp1_form=e[1], interaction_type=e[2], evidence=e[3], biological_context=e[4], cns_or_microglia=e[5],
                     direction_established=e[6], reference=e[7], hypotheses=e[8], partner_rna_in_this_dataset=s,
                     note="Partner mRNA change (or its absence) says nothing about SPP1 binding or protein activity."))
pd.DataFrame(erow).to_csv(P("results/spp1_interactome/spp1_interaction_evidence.tsv"), sep="\t", index=False)

# ------------------------------------------------------------------ proximal partner panel (7.4)
panel = {"Spp1": ("target", "-", "H1-H9"), "Itgav": ("extracellular receptor", "ITGAV;ITGB3/B5/B1", "H1_integrin_FAK_Src_downstream;H4_focal_adhesion_structural"),
         "Itgb1": ("extracellular receptor", "ITGAV;ITGB1, ITGA4/5/9;ITGB1", "H1_integrin_FAK_Src_downstream;H4_focal_adhesion_structural"),
         "Itgb3": ("extracellular receptor", "ITGAV;ITGB3", "H1_integrin_FAK_Src_downstream"), "Itgb5": ("extracellular receptor", "ITGAV;ITGB5", "H4_PS_bridging_ligands"),
         "Itga4": ("extracellular receptor", "ITGA4;ITGB1/B7", "H4_migration_chemotaxis_receptors"), "Itga5": ("extracellular receptor", "ITGA5;ITGB1", "H4_focal_adhesion_structural"),
         "Itga9": ("extracellular receptor", "ITGA9;ITGB1", "H4_migration_chemotaxis_receptors"), "Itgb7": ("extracellular receptor", "ITGA4;ITGB7", "H4_migration_chemotaxis_receptors"),
         "Cd44": ("extracellular receptor", "CD44", "H7_CD44_hyaluronan;H4_ERM_vimentin_CD44_linkers"),
         "Myd88": ("intracellular partner", "MYD88", "H5_MyD88_IRAK_TRAF6_TAK1_IKK;TF_NFKB_RELA_targets"), "Irak1": ("intracellular partner", "IRAK1", "H5_MyD88_IRAK_TRAF6_TAK1_IKK"),
         "Traf2": ("intracellular partner", "TRAF2", "H5_CD40_TRAF"), "Traf3": ("intracellular partner", "TRAF3", "H6_TRAF3_TBK1_IRF3_IRF7_axis;H6_ISG_footprint"),
         "Syk": ("intracellular partner", "SYK", "H1_TREM2_TYROBP_ITAM_proximal;H1_CLEC7A_SYK_CARD9;H1_TREM2_dependent_DAM_targets_noSpp1"),
         "Pik3r1": ("intracellular partner", "PIK3R1 (p85a)", "H1_class_I_PI3K_AKT;H8_AMPK_mTOR_components"), "Vim": ("intracellular partner", "VIM", "H9_vimentin_intermediate_filaments"),
         "Bcl6": ("intracellular partner", "BCL6", "H9_BCL6_corepressor"), "Epas1": ("intracellular partner", "EPAS1 (HIF2a)", "H8_EPAS1_HIF2A_axis;TF_HIF1A_targets"),
         "Trp53": ("intracellular partner", "TP53", "H9_p53_target_footprint")}
ctx = {r["spp1_partner"]: r for r in erow}
prow = []
for g, (kind, partner, mods) in panel.items():
    r = gene_row(g); r["partner_class"] = kind
    pr = next((v for k, v in ctx.items() if k.startswith(partner.split(";")[0].split(" ")[0]) or partner.startswith(k.split(" ")[0])), None)
    r["interaction_established_in"] = pr["biological_context"] + " | " + pr["cns_or_microglia"] if pr else "-"
    md = []
    for m in mods.split(";"):
        if m in HE.index:
            x = HE.loc[m]; md.append(f"{m}: NES {x.gsea_NES:+.2f} p={x.gsea_p:.3f}; camera p={x.camera_p:.3f}")
    r["associated_downstream_modules"] = " | ".join(md)
    r["caveat"] = "Absence of mRNA change is not evidence against regulation of protein activity."
    prow.append(r)
PP = pd.DataFrame(prow)
PP.to_csv(P("results/spp1_interactome/proximal_spp1_partner_expression.tsv"), sep="\t", index=False)

# ------------------------------------------------------------------ lipid modules (Fig 5 categories)
LIP = {"cholesterol synthesis": ["H3a_cholesterol_biosynthesis_enzymes", "H3a_SREBP2_regulatory_axis"],
       "cholesterol uptake": ["H3b_cholesterol_lipoprotein_uptake"],
       "cholesterol efflux (LXR)": ["H3b_LXR_target_efflux_footprint", "H3b_LXR_RXR_regulators", "H7_lipoprotein_secretion_APOE"],
       "cholesterol storage": ["H3b_cholesterol_esterification_storage", "H3b_cholesteryl_ester_hydrolysis_mobilization"],
       "fatty-acid synthesis": ["H3c_fatty_acid_synthesis_SREBP1", "H3c_fatty_acid_activation_ACSL"],
       "triglyceride synthesis": ["H3c_triglyceride_synthesis"],
       "lipid droplet biogenesis": ["H3c_lipid_droplet_biogenesis_coat"],
       "lipid droplet mobilization": ["H3c_lipid_droplet_mobilization_lipolysis", "H3c_lipolysis_inhibitors"],
       "phosphoinositide signaling": ["H2_PI3P_PI35P2_endosomal_lipid_kinases", "H2_PIP3_PI45P2_phosphatases", "H1_class_I_PI3K_AKT"],
       "phospholipid synthesis/remodeling": ["H3d_phospholipid_synthesis_Kennedy", "H3d_phospholipid_remodeling_acyltransferases", "H3d_phospholipases"],
       "sphingolipid metabolism": ["H3e_sphingolipid_de_novo_synthesis", "H3e_sphingolipid_catabolism", "H3e_S1P_axis", "H3e_ganglioside_synthesis"],
       "lysosomal lipid processing": ["H3f_lysosomal_lipid_processing", "H3f_BMP_LBPA_associated", "H3f_lipophagy"],
       "oxysterol metabolism": ["H6_oxysterol_enzymes", "H6_oxysterol_sensing_effectors"],
       "fatty-acid oxidation": ["H3g_mitochondrial_FAO", "H3g_peroxisomal_FAO", "H3g_ACOT_family", "H3g_PPAR_target_footprint", "H3g_PPAR_regulators"],
       "lipid peroxidation / ferroptosis": ["H3h_peroxidation_ferroptosis_drivers", "H3h_ferroptosis_defense"]}
lrows = []
for cat, mods in LIP.items():
    for m in mods:
        x = HE.loc[m]; lrows.append(dict(lipid_category=cat, module=m, **{k: x[k] for k in KEYCOLS}))
LT = pd.DataFrame(lrows)
LT.to_csv(P("results/lipid_metabolism/lipid_metabolism_modules.tsv"), sep="\t", index=False)
long = pd.read_csv(P("gene_sets/hypothesis_gene_sets_long.tsv"), sep="\t")
lg = []
for cat, mods in LIP.items():
    for m in mods:
        for gid, gsym in long[long.module == m][["ensembl_gene_id", "gene_symbol_mouse"]].itertuples(index=False):
            r = gene_row(gsym) if gid == gid else {"gene": gsym}
            r.update(lipid_category=cat, module=m); lg.append(r)
pd.DataFrame(lg).to_csv(P("results/lipid_metabolism/lipid_gene_level_detail.tsv"), sep="\t", index=False)

# ------------------------------------------------------------------ amyloid handling models (A-G)
MM = json.load(open(P("gene_sets/amyloid_model_module_map.json")))
arows = []
for model, mods in MM.items():
    for m in mods:
        x = HE.loc[m]; arows.append(dict(model=model, module=m, **{k: x[k] for k in KEYCOLS}))
AT = pd.DataFrame(arows)
AT.to_csv(P("results/amyloid_models/amyloid_handling_modules.tsv"), sep="\t", index=False)
AS = AT.groupby("model").agg(n_modules=("module", "size"), median_NES=("gsea_NES", "median"), n_NES_neg=("gsea_NES", lambda v: (v < 0).sum()),
                            n_gsea_p05=("gsea_p", lambda v: (v < 0.05).sum()), min_gsea_p=("gsea_p", "min"), n_camera_p05=("camera_p", lambda v: (v < 0.05).sum()),
                            n_any_method_p05=("n_methods_p05", lambda v: (v > 0).sum()))
AS.to_csv(P("results/amyloid_models/amyloid_model_summary.tsv"), sep="\t")

# ------------------------------------------------------------------ microglial states
SIG = {  # module: (original contrast, species/model, direction of signature in its original contrast)
 "ST_homeostatic_brief": ("homeostatic genes (brief list)", "mouse", "down in DAM/MGnD vs homeostatic"),
 "ST_homeostatic_extended": ("DAM vs homeostatic microglia (scRNA-seq)", "mouse 5xFAD (Keren-Shaul 2017); APP/PS1, SOD1, EAE (Krasemann 2017)", "down in DAM"),
 "ST_DAM_brief_withSpp1": ("DAM genes (brief)", "mouse", "up in DAM"), "ST_DAM_brief_noSpp1": ("DAM genes (brief), Spp1 removed", "mouse", "up in DAM"),
 "ST_DAM_stage1_TREM2_independent": ("DAM stage 1 vs homeostatic", "mouse 5xFAD, scRNA-seq", "up in DAM1 (TREM2-independent)"),
 "ST_DAM_stage2_TREM2_dependent_withSpp1": ("DAM stage 2 vs stage 1", "mouse 5xFAD, scRNA-seq", "up in DAM2 (TREM2-dependent)"),
 "ST_DAM_stage2_TREM2_dependent_noSpp1": ("DAM stage 2, Spp1 removed", "mouse 5xFAD", "up in DAM2"),
 "ST_MGnD_APOE_dependent": ("MGnD vs homeostatic", "mouse APP/PS1, SOD1, EAE", "up in MGnD"), "ST_MGnD_noSpp1": ("MGnD, Spp1 removed", "mouse", "up in MGnD"),
 "ST_ARM_activated_response": ("ARM vs homeostatic", "mouse App-NL-G-F, scRNA-seq", "up in ARM"),
 "ST_IRM_interferon_responsive": ("IRM vs homeostatic", "mouse App-NL-G-F", "up in IRM"),
 "ST_LDAM_lipid_droplet": ("LD-high vs LD-low microglia, aged mouse", "mouse aged hippocampus", "up in LDAM"),
 "ST_ACSL1_LD_microglia": ("ACSL1+ LD microglia, APOE4/4 AD", "human snRNA-seq + iPSC microglia", "up in ACSL1+ LD-rich microglia"),
 "ST_proliferative": ("cycling microglia", "mouse", "up in proliferating"), "ST_phagocytic_lysosomal": ("phagocytic/lysosomal programme", "mouse", "up in phagocytic"),
 "ST_stress_exvivo_activation": ("ex vivo dissociation activation", "mouse/human", "up with enzymatic dissociation (technical)"),
 "ST_glucocorticoid_stress": ("glucocorticoid response", "mouse", "up with systemic stress"), "ST_MHCII_antigen_presentation": ("MHC-II arm of ARM", "mouse", "up in ARM/MHC-II+"),
 "ST_BAM": ("BAM vs microglia", "mouse", "up in BAM (admixture)"), "ST_plaque_associated": ("plaque-associated vs distal microglia", "mouse amyloid models", "up near plaques"),
}
srows = []
for m, (ctr, sp, dirn) in SIG.items():
    x = HE.loc[m]
    toward = "toward" if (x.gsea_NES > 0) == ("up" in dirn.split(" in")[0]) else "away from"
    srows.append(dict(signature=m, original_contrast=ctr, species_model=sp, signature_direction=dirn, **{k: x[k] for k in KEYCOLS},
                      shift_relative_to_signature_state=f"{toward} the signature state (GSEA NES {x.gsea_NES:+.2f}, p={x.gsea_p:.3f})",
                      reconstruction="marker-gene reconstruction from main-text genes; supplementary tables not reachable"))
ST = pd.DataFrame(srows)
ST.to_csv(P("results/microglial_states/microglial_state_signatures.tsv"), sep="\t", index=False)
# uncoupling of DAM components (gene-level effect per component)
COMP = {"DAM_core_TREM2_ITAM": ["Trem2", "Tyrobp", "Cst7", "Itgax", "Clec7a", "Cd9", "Lpl", "Axl"],
        "DAM_lipid_APOE_arm": ["Apoe", "Gpnmb", "Fabp5", "Lgals3", "Igf1", "Ch25h", "Lpl", "Abca1", "Plin2", "Lipa"],
        "DAM_interferon_arm": ["Ifit1", "Ifit3", "Irf7", "Isg15", "Bst2", "Rtp4", "Oasl2", "Usp18"],
        "DAM_inflammatory_arm": ["Tnf", "Il1b", "Ccl3", "Ccl4", "Cxcl2", "Nfkbia", "Tnfaip3", "Ccl2"],
        "DAM_phagolysosomal_arm": ["Cd68", "Ctsb", "Ctsd", "Ctsz", "Lamp1", "Hexb", "Cd63", "Lyz2"],
        "DAM_MHCII_arm": ["Cd74", "H2-Aa", "H2-Ab1", "H2-Eb1"], "homeostatic": ["P2ry12", "Tmem119", "Sall1", "Cx3cr1", "Gpr34", "Hexb", "Fcrl2", "Olfml3"]}
crows = []
for c, genes in COMP.items():
    for g in genes:
        r = gene_row(g); r["component"] = c; crows.append(r)
CT = pd.DataFrame(crows)
CT.to_csv(P("results/microglial_states/DAM_component_uncoupling_gene_level.tsv"), sep="\t", index=False)
CS = CT.groupby("component").agg(n=("gene", "size"), mean_log2FC=("log2FC", "mean"), median_log2FC=("log2FC", "median"),
                                 n_down=("log2FC", lambda v: (v < 0).sum()), n_p05=("pvalue", lambda v: (v < 0.05).sum()), mean_NTC_cpm=("NTC_mean_cpm", "mean"))
CS.to_csv(P("results/microglial_states/DAM_component_uncoupling_summary.tsv"), sep="\t")

# ------------------------------------------------------------------ TF / pathway footprint activity (ULM on Wald stat)
rnk = de.set_index("gene_id").stat
def ulm(ids):
    x = rnk.index.isin(ids).astype(float)
    if x.sum() < 3: return np.nan, np.nan, int(x.sum())
    f = sm.OLS(rnk.values, sm.add_constant(x)).fit()
    return f.tvalues[1], f.pvalues[1], int(x.sum())
hyp = load_sets()
TFMAP = {"SREBF2": "TF_SREBF2_targets", "SREBF1": "TF_SREBF1_targets", "NR1H3/LXR": "TF_LXR_NR1H3_targets", "PPAR family": "TF_PPAR_targets",
         "TFEB/TFE3/MITF": "TF_TFEB_TFE3_MITF_CLEAR", "HIF1A": "TF_HIF1A_targets", "NFE2L2/NRF2": "TF_NFE2L2_targets", "TP53": "TF_TP53_targets",
         "STAT1/STAT2/IRF9 (ISGF3)": "TF_STAT1_STAT2_IRF_ISGF3_targets", "NF-kB/RELA": "TF_NFKB_RELA_targets", "STAT3": "TF_STAT3_targets",
         "AP-1 (IEG; dissociation-confounded)": "TF_AP1_immediate_early", "SMAD2/3": "TF_SMAD_targets", "NR3C1 (GR)": "TF_GR_NR3C1_targets"}
HALL = {"NF-kB/RELA": "HALLMARK_TNFA_SIGNALING_VIA_NFKB", "STAT3": "HALLMARK_IL6_JAK_STAT3_SIGNALING", "STAT1/STAT2/IRF9 (ISGF3)": "HALLMARK_INTERFERON_ALPHA_RESPONSE",
        "HIF1A": "HALLMARK_HYPOXIA", "TP53": "HALLMARK_P53_PATHWAY", "SMAD2/3": "HALLMARK_TGF_BETA_SIGNALING", "SREBF2": "HALLMARK_CHOLESTEROL_HOMEOSTASIS",
        "mTORC1 (pathway footprint)": "HALLMARK_MTORC1_SIGNALING", "PI3K-AKT-mTOR (pathway footprint)": "HALLMARK_PI3K_AKT_MTOR_SIGNALING",
        "IFN-gamma (pathway footprint)": "HALLMARK_INTERFERON_GAMMA_RESPONSE"}
hg = {l.split("\t")[0]: l.rstrip("\n").split("\t")[2:] for l in open(P("gene_sets/global/Hallmark_v7.0_mouse_ensembl.gmt"))}
hga = gsea[gsea.database == "Hallmark_v7.0"].set_index("pathway")
trows = []
for tf, m in TFMAP.items():
    t, p, n = ulm(hyp[m]); x = HE.loc[m]
    trows.append(dict(regulator=tf, footprint_source="curated frozen target set (" + m + ")", n_targets_tested=n, ulm_t=t, ulm_p=p,
                      gsea_NES=x.gsea_NES, gsea_p=x.gsea_p, camera_p=x.camera_p, camera_direction=x.camera_direction, fry_p=x.fry_p,
                      inferred_activity="lower in Spp1-siRNA" if t < 0 else "higher in Spp1-siRNA"))
for tf, h in HALL.items():
    t, p, n = ulm(hg[h]); x = hga.loc[h]
    trows.append(dict(regulator=tf, footprint_source="MSigDB Hallmark v7.0 " + h, n_targets_tested=n, ulm_t=t, ulm_p=p, gsea_NES=x.NES, gsea_p=x.pval,
                      camera_p=x.camera_p, camera_direction=x.camera_direction, inferred_activity="lower in Spp1-siRNA" if t < 0 else "higher in Spp1-siRNA"))
TF = pd.DataFrame(trows)
TF["ulm_FDR"] = multipletests(TF.ulm_p, method="fdr_bh")[1]
NP = ["SPI1/PU.1", "IRF3", "IRF7", "IRF8", "BCL6", "CEBP family", "MITF (separately from TFEB)", "EPAS1/HIF2A (separately from HIF1A)", "TFE3 (separately)", "PPARA vs PPARD vs PPARG (separately)"]
for tf in NP:
    TF.loc[len(TF)] = dict(regulator=tf, footprint_source="NOT PERFORMED: no validated microglial target set available offline (CollecTRI/DoRothEA unreachable)")
TF["caveat"] = "Indirect transcriptional footprint; not a biochemical activity measurement."
TF.to_csv(P("results/transcription_factor_activity/transcription_factor_activity.tsv"), sep="\t", index=False)

# ------------------------------------------------------------------ published signature comparison
PUB = [
 ("Keren-Shaul 2017 Cell: DAM stage 1", "ST_DAM_stage1_TREM2_independent", "5xFAD vs WT microglia, scRNA-seq", "mouse", "up in DAM1"),
 ("Keren-Shaul 2017 Cell: DAM stage 2 (no Spp1)", "ST_DAM_stage2_TREM2_dependent_noSpp1", "DAM2 vs DAM1", "mouse", "up in DAM2 (TREM2-dependent)"),
 ("Keren-Shaul 2017 / Krasemann 2017: homeostatic", "ST_homeostatic_extended", "DAM/MGnD vs homeostatic", "mouse", "down in DAM"),
 ("Krasemann 2017 Immunity: MGnD (no Spp1)", "ST_MGnD_noSpp1", "MGnD vs homeostatic", "mouse", "up in MGnD"),
 ("Sala Frigerio 2019 Cell Rep: ARM", "ST_ARM_activated_response", "ARM vs homeostatic", "mouse App-NL-G-F", "up in ARM"),
 ("Sala Frigerio 2019 / Roy 2022: IRM / IFN", "ST_IRM_interferon_responsive", "IRM vs homeostatic", "mouse", "up in IRM"),
 ("Marschallinger 2020 Nat Neurosci: LDAM", "ST_LDAM_lipid_droplet", "LD-high vs LD-low microglia", "mouse aged", "up in LDAM"),
 ("Haney 2024 Nature: ACSL1+ LD microglia", "ST_ACSL1_LD_microglia", "ACSL1+ vs other microglia, APOE4/4 AD", "human (mapped by symbol)", "up in ACSL1+"),
 ("Wang 2022 Cell: TREM2/SYK-dependent DAM targets", "H1_TREM2_dependent_DAM_targets_noSpp1", "TREM2 or SYK loss reduces DAM", "mouse 5xFAD", "down with TREM2/SYK loss"),
 ("Nugent 2020 Neuron: cholesterol biosynthesis/SREBP2 (TREM2 loss + demyelination)", "H3a_cholesterol_biosynthesis_enzymes", "TREM2 KO vs WT after cuprizone", "mouse", "direction context-dependent; gene list only"),
 ("Heckmann 2019 Cell: LANDO components", "H2_LAP_LANDO_specific", "Rubicon/ATG5 loss", "mouse 5xFAD", "components only (no transcriptional signature)"),
 ("Venegas 2017 / Heneka 2013: inflammasome", "H5_inflammasome_assembly_pyroptosis", "NLRP3/ASC loss reduces amyloid", "mouse APP/PS1", "components only"),
 ("Huang 2021 Nat Immunol: TAM receptors", "H4_TAM_receptors", "Axl/Mertk loss", "mouse APP/PS1", "components only"),
]
NOTDONE = [("Qiu 2023 PNAS: OPN+ CD11c+ microglia signature", "supplementary gene table not reachable (pnas.org blocked)"),
           ("De Schepper 2023 Nat Neurosci: SPP1-dependent perivascular/phagocytic states", "supplementary tables not reachable (nature.com blocked)"),
           ("Nature Medicine 2025 (10.1038/s41591-025-03574-1): human amyloid-clearance microglia after immunotherapy", "supplementary tables not reachable; cannot reconstruct without verified gene list"),
           ("Nat Commun 2025 (10.1038/s41467-025-64161-z): 5xFAD microglia depletion lipid signature", "supplementary tables not reachable"),
           ("Ulland 2017 Cell: TREM2 metabolic fitness signature", "supplementary tables not reachable; glycolysis/mTOR covered by H8 modules"),
           ("Yuan 2016 Neuron / Condello 2015 Nat Commun", "imaging/compaction studies: no transcriptional signature exists; barrier genes covered by H4_plaque_barrier_compaction"),
           ("Drieu 2022 Nature: BAM and CSF flow", "BAM-specific; BAM admixture covered by ST_BAM panel only")]
lrows = []
for name, m, ctr, sp, dirn in PUB:
    x = HE.loc[m]
    conc = "n/a (component set)" if "components" in dirn or "context" in dirn else (
        "concordant with the signature state" if ((x.gsea_NES > 0) == ("up" in dirn.split(" ")[0] or dirn.startswith("up"))) else "discordant (shift away from the signature state)")
    lrows.append(dict(published_signature=name, module=m, original_contrast=ctr, species_model=sp, signature_direction=dirn,
                      ortholog_mapping="mouse symbols directly (human signature mapped by symbol)" if "human" in sp else "mouse symbols",
                      gsea_NES=x.gsea_NES, gsea_p=x.gsea_p, gsea_FDR_family=x.gsea_FDR_family, camera_p=x.camera_p, fry_p=x.fry_p,
                      concordance_with_Spp1siRNA=conc, status="performed (marker reconstruction; not the full published table)"))
for name, why in NOTDONE:
    lrows.append(dict(published_signature=name, status="NOT PERFORMED: " + why))
pd.DataFrame(lrows).to_csv(P("results/literature_signatures/published_signature_comparison.tsv"), sep="\t", index=False)

# ------------------------------------------------------------------ shared leading-edge genes across hypotheses
le = HE[(HE.gsea_p < 0.1) & HE.hypothesis.isin([f"H{i}" for i in range(1, 10)] + ["AMY"])]
cnt_le = {}
for m, r in le.iterrows():
    for g in str(r.gsea_leading_edge).split(";"):
        if g and g != "nan":
            cnt_le.setdefault(g, []).append(m)
SL = pd.DataFrame([dict(gene=g, n_modules=len(v), n_hypotheses=len(set(HE.loc[v, "hypothesis"])), hypotheses=";".join(sorted(set(HE.loc[v, "hypothesis"]))),
                        modules=";".join(v)) for g, v in cnt_le.items()])
SL = SL.merge(pd.DataFrame([gene_row(g) for g in SL.gene])[["gene", "log2FC", "pvalue", "padj", "microglia_intrinsic", "NTC_mean_cpm"]], on="gene", how="left")
SL.sort_values(["n_hypotheses", "n_modules"], ascending=False).to_csv(P("results/network/shared_leading_edge_genes.tsv"), sep="\t", index=False)
# module redundancy (Jaccard) among nominally enriched modules
mods = list(le.index); jac = []
for i, a in enumerate(mods):
    for b in mods[i + 1:]:
        A, B = set(hyp[a]), set(hyp[b]); j = len(A & B) / len(A | B)
        if j > 0: jac.append(dict(module_a=a, module_b=b, jaccard=j, shared=len(A & B)))
pd.DataFrame(jac).sort_values("jaccard", ascending=False).to_csv(P("results/network/module_overlap_jaccard_nominal_modules.tsv"), sep="\t", index=False)

pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 50)
print(PP[["gene", "partner_class", "NTC_mean_cpm", "log2FC", "padj"]].round(3).to_string())
print(LT[["lipid_category", "module", "gsea_NES", "gsea_p", "camera_p", "fry_p", "consensus_direction", "mean_log2FC", "top_genes"]].round(3).to_string())
print(AS.round(3).to_string())
print(ST[["signature", "gsea_NES", "gsea_p", "camera_p", "fry_p", "mean_log2FC"]].round(3).to_string())
print(CS.round(3).to_string())
print(TF[["regulator", "footprint_source", "ulm_t", "ulm_p", "ulm_FDR", "gsea_NES", "gsea_p", "camera_p"]].round(3).head(24).to_string())
print(SL.sort_values(["n_hypotheses", "n_modules"], ascending=False).head(25).to_string())

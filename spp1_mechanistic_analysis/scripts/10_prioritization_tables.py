"""Hypothesis prioritization (README section 12), candidate validation targets (section 16) and
contradictory / negative findings. Ordinal scores (0 = none/against, 1 = partial, 2 = clear) are heuristic summaries
of the tables cited in each row; they are NOT probabilities and NOT independent evidence."""
import os, sys
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *

C = ["c1_proximal_partner_expression", "c2_enrichment_strength_coherence", "c3_cross_method_consistency", "c4_TF_footprint_support",
     "c5_relevance_diffuse_vs_compact", "c6_literature_strength", "c7_distinctiveness", "c8_testable_predictions", "c9_contradictory_evidence_(2=none)",
     "c10_robustness_to_composition_and_analysis"]
R = [
 ("H1", "SYK-dependent receptor coupling", [0, 1, 1, 0, 1, 2, 1, 2, 1, 1], "Moderate transcriptomic support",
  "TREM2-dependent DAM output lower (GSEA NES -2.39, family FDR 0.024; intrinsic FDR 0.016) and TREM2-TYROBP-ITAM proximal module lower (fry p 0.010, roast p 0.008; below NTC range in 3/3 Spp1 mice). Trem2, Tyrobp, Syk, Inpp5d, Plcg2 mRNAs flat. Inhibitory ITIM/phosphatase module ALSO lower (fry p 0.005), so no activating-vs-inhibitory imbalance. Camera n.s. (p 0.09-0.11).",
  "Supports reduced TREM2-programme OUTPUT, not altered receptor coupling; receptor-proximal signalling (pSYK) is indeterminate from RNA."),
 ("H2", "Phosphoinositide-dependent endolysosomal trafficking", [0, 2, 1, 1, 1, 1, 1, 2, 0, 2], "Contradictory transcriptomic evidence",
  "Lysosomal proteolysis (NES -2.13), V-ATPase (NES -2.30; fry p 0.017; 3/3 mice below NTC) and CLEAR/TFEB targets (NES -2.20) all LOWER, robust to the intrinsic-gene universe (family FDR 0.011). Phosphoinositide kinases/phosphatases, endosome maturation, recycling, retromer, canonical autophagy and LAP/LANDO modules unchanged.",
  "The brief predicts increased degradative machinery; the data show modestly decreased lysosomal/acidification transcripts and no change in trafficking or PI modules. Does not exclude post-transcriptional improvement of degradation."),
 ("H3", "Lipid metabolic remodeling", [0, 2, 1, 2, 2, 2, 1, 2, 1, 1], "Moderate transcriptomic support",
  "Selective: sterol biosynthesis (NES -2.14; SREBP2 ULM t -5.4) and SREBP2 regulators (Insig1 -0.39, Ldlr -0.26, Hmgcr -0.26) lower; Ch25h -0.51 (padj 0.011); lipid-associated DAM genes lower (Apoe -0.36, Gpnmb -0.74, Fabp5 -0.31 padj 0.049). Published lipid-droplet-microglia signatures also lower (LDAM family FDR 0.013; ACSL1+ FDR 0.002), though they share genes with the APOE/lipid-DAM set. Sphingolipid catabolism lower (family FDR 0.075); ferroptosis/peroxidation drivers nominally lower (fry p 0.013) with defence unchanged. FA synthesis, TG synthesis, LD coat, phospholipid, FAO and PPAR modules unchanged. Camera n.s. for every lipid module.",
  "Strongest specific signal is reduced sterol synthesis + lipid-associated DAM arm, not a global lipid change; mobilization/efflux/storage indeterminate."),
 ("H4", "Phagocytic substrate selection / plaque architecture", [0, 1, 1, 0, 2, 1, 1, 2, 1, 1], "Weak transcriptomic support",
  "SPP1 receptors (integrins, CD44) flat; TAM receptors and PS-bridging ligands unchanged; phagocytic-cup Arp2/3 (fry p 0.028) and Rho-GTPase (fry p 0.041) modules modestly lower; plaque-barrier module lower (fry p 0.041; NES -1.59, FDR 0.16). No divergence between complement, synaptic, efferocytic and myelin modules.",
  "No transcriptomic evidence of a switch in substrate preference; substrate selection must be tested functionally."),
 ("H5", "TLR/inflammasome-dependent seeding", [0, 0, 0, 1, 2, 2, 1, 2, 0, 0], "Indeterminate with RNA-seq",
  "Inflammasome sensors (NES -1.18, p 0.29) and assembly/pyroptosis (NES -0.58, p 0.94) unchanged; Nlrp3, Pycard, Casp1, Il1b flat. NF-kB/TNF footprints higher (Hallmark TNFA NES +2.11) but they track the ex vivo activation/IEG axis, which is high in NTC-1 as well.",
  "No reduced-priming signature. ASC speck release and caspase-1 activity are invisible to RNA, so the hypothesis is not disproven."),
 ("H6", "iOPN-TRAF3-IFN-CH25H sterol axis", [0, 1, 1, 0, 1, 1, 1, 2, 0, 1], "Contradictory transcriptomic evidence",
  "ISG footprint unchanged (NES -0.78, p 0.81), IRM signature unchanged, TRAF3/TBK1/IRF axis unchanged; yet Ch25h is lower (log2FC -0.51, padj 0.011; 3/3 mice) with sterol-synthesis genes.",
  "The CH25H/sterol endpoint is supported but the IFN-dependent route is not: Ch25h falls without any interferon change, so an IFN-independent route (e.g. lipid-DAM/LXR or TLR) is more compatible."),
 ("H7", "ECM remodeling / extracellular Abeta turnover", [0, 1, 0, 0, 2, 1, 1, 2, 1, 0], "Weak transcriptomic support",
  "ECM glycoprotein module higher (NES +1.94) but driven by carry-over (falls to +0.78 in intrinsic genes). Extracellular Abeta-protease module nominally higher (NES +1.68, p 0.007; camera p 0.38). APOE-lipoprotein (intrinsic NES -1.91, FDR 0.011) and EV-biogenesis (intrinsic NES -1.91, FDR 0.011) modules lower. CD44-hyaluronan lower (fry p 0.037).",
  "Reduced APOE-lipoprotein / EV output is the most relevant intrinsic signal; protease changes are weak."),
 ("H8", "Mitochondrial fitness, hypoxia, oxidative lipid damage", [0, 1, 0, 1, 1, 1, 1, 2, 1, 0], "Weak transcriptomic support",
  "HIF1 footprint higher in all genes (NES +1.66) but lower in intrinsic genes (NES -1.02): carry-over-driven. Hallmark mTORC1 lower (NES -1.60; intrinsic -1.86), glycolysis lower in intrinsic genes; OXPHOS mixed; TCA modestly lower (fry p 0.048). NRF2 footprint unchanged.",
  "Possible modest reduction in anabolic/mTORC1-linked programme, consistent with a dampened DAM state; no hypoxia or oxidative-damage signature."),
 ("H9", "Alternative intracellular SPP1 interactions", [1, 1, 1, 1, 0, 0, 1, 1, 1, 0], "Weak transcriptomic support",
  "Vim higher (log2FC +0.41, padj 0.007) but flagged carry-over-sensitive; constitutive proteasome lower (roast p 0.026); p53 targets nominally higher (roast p 0.015) with Hallmark P53 NES +1.44. BCL6, SUMO, Wnt, NOTCH, YAP/TAZ unchanged.",
  "Exploratory; no coherent alternative pathway."),
 ("AMY-E", "Reduced amyloid production (microglial genes)", [0, 0, 0, 0, 1, 1, 1, 1, 1, 1], "Indeterminate with RNA-seq",
  "Microglial App, Adam10, Psen1, Ncstn and the secretase module unchanged (NES -1.01, p 0.44); Ifitm3 unchanged. Neuronal transgene-derived Abeta production cannot be measured here.", "Indeterminate."),
]
rows = []
for hid, name, sc, cls, ev, interp in R:
    d = dict(hypothesis=hid, name=name, classification=cls, ordinal_total_out_of_20=sum(sc))
    d.update(dict(zip(C, sc))); d.update(key_evidence=ev, interpretation=interp,
                                        note="Ordinal heuristic, not a probability. Absence of a transcriptional signature does not disprove a mechanism.")
    rows.append(d)
pd.DataFrame(rows).to_csv(P("results/hypothesis_prioritization.tsv"), sep="\t", index=False)

V = [
 ("SPP1 protein (secreted full-length vs thrombin/MMP-cleaved; intracellular)", "Western/ELISA of brain lysate and CSF; IF in CD11c+/Clec7a+ plaque-associated microglia", "Confirms knockdown at protein level and which form is lost", "Without protein loss, all downstream interpretations fail", "all", "highest"),
 ("APOE (microglial, plaque-associated) and APOE lipidation", "IF of APOE around plaques (diffuse vs compact); native PAGE for lipidated APOE; sorted-microglia APOE ELISA", "Apoe mRNA -22% (p 0.002), lipoprotein module lower in intrinsic genes", "Lower plaque-associated APOE in Spp1-siRNA, particularly around diffuse deposits, supports Model D/lipid-DAM", "Model D vs B/A", "highest"),
 ("GPNMB, FABP5, CD63, LGALS3 protein", "IF / sorted-cell flow on plaque-associated microglia", "Gpnmb -40%, Fabp5 -19% (padj 0.049), Cd63 -15%", "Protein loss confirms dampened lipid-associated DAM arm", "H3 lipid-DAM vs global DAM loss", "high"),
 ("CH25H protein and 25-hydroxycholesterol", "LC-MS oxysterols in sorted microglia/brain; CH25H IF", "Ch25h -30% (padj 0.011), 3/3 mice", "Lower 25-HC supports sterol arm; unchanged 25-HC weakens it", "H6 IFN-route vs IFN-independent; H3", "high"),
 ("Cholesterol synthesis flux, free vs esterified cholesterol, lipid droplets", "Targeted lipidomics of sorted microglia; BODIPY/LipidTOX; deuterated-water sterol synthesis", "SREBP2 targets lower (ULM t -5.4); Soat1/Plin2 lean lower", "Lower de novo synthesis and CE/LD content supports reduced lipid-laden DAM", "H3 storage vs efflux", "high"),
 ("Lysosomal function: pH, cathepsin B/D activity, Abeta pulse-chase", "LysoSensor/LysoTracker, Magic Red, ex vivo microglia Abeta42 pulse-chase", "V-ATPase, cathepsin, CLEAR modules lower (opposite to H2 prediction)", "Unchanged or reduced degradation refutes 'improved degradation' (Model B); increased would show post-transcriptional compensation", "Model B vs D/C", "high"),
 ("Microglial plaque coverage and plaque-type-specific association", "Iba1/CD68/Clec7a coverage of X-34-dense vs 6E10-diffuse deposits", "DAM/plaque-associated modules lower in 2-3/3 mice", "Reduced coverage of diffuse deposits with preserved coverage of compact cores supports a barrier/seeding model; it also tests the reverse-causality alternative", "Model C vs D; reverse causality", "highest"),
 ("pSYK / pAKT / pPLCG2 after TREM2 or Clec7a stimulation", "Phospho-flow on acutely isolated microglia", "TREM2-ITAM proximal module lower (fry p 0.01), mRNAs flat", "Reduced pSYK supports altered receptor coupling (H1); unchanged supports output-only change", "H1 coupling vs state", "medium"),
 ("Sequential biochemical Abeta extraction (TBS / Triton / formic acid)", "ELISA of soluble, membrane-associated and insoluble Abeta", "-", "Selective loss of the TBS/Triton pools vs FA pool separates reduced seeding/turnover from clearance of fibrils", "Models D/F vs A/B", "highest"),
 ("Extracellular SPP1 rescue vs silencing-resistant intracellular SPP1", "Recombinant OPN ICV during knockdown; AAV iOPN lacking signal peptide in microglia", "-", "Rescue of the DAM-lipid arm by sOPN implicates the extracellular route; by iOPN, the intracellular route", "intracellular vs extracellular SPP1", "high"),
 ("Conditioned-medium Abeta seeding and ASC specks", "Seeding assay with microglial conditioned medium; ASC speck ELISA", "Inflammasome transcripts unchanged", "Lower seeding with unchanged ASC implicates lipid/APOE particles over inflammasome", "Model D: lipid vs inflammasome", "medium"),
 ("Microglia-intrinsic Ch25h, Mrc2, Chst1, Lat2, Mcoln3", "qPCR on FACS-sorted P2ry12+ microglia (higher purity than MACS)", "intrinsic FDR<0.05 genes beyond Spp1", "Replication in a purer sort with balanced library quality", "technical confound", "high"),
]
pd.DataFrame(V, columns=["target", "assay", "rationale_from_this_dataset", "what_supports_vs_weakens", "discriminates", "priority"]).to_csv(
    P("results/candidate_validation_targets.tsv"), sep="\t", index=False)

N = [
 ("contradictory", "H2", "Lysosomal proteolysis, V-ATPase and CLEAR/TFEB target modules are LOWER, not higher, after Spp1 silencing", "hypothesis_enrichment.tsv"),
 ("contradictory", "H6", "Ch25h decreases without any change in the ISG footprint, IRM signature or TRAF3/TBK1/IRF axis: the interferon step of the proposed chain is not supported", "hypothesis_enrichment.tsv; transcription_factor_activity.tsv"),
 ("contradictory", "H5", "Brief predicts reduced inflammasome priming; inflammasome modules unchanged and the NF-kB footprint is higher (IEG/dissociation-confounded)", "hypothesis_enrichment.tsv"),
 ("negative", "H1/H4", "No mRNA change in any SPP1 receptor (Itgav, Itgb1/3/5, Itga4/5/9, Itgb7, Cd44) or in Myd88, Irak1, Traf2/3, Syk, Bcl6, Trp53 (all padj > 0.79). Two listed intracellular partners DO change: Vim +0.41 (padj 0.007) and Epas1 +0.49 (padj 0.055), both carry-over-flagged; Pik3r1 is +0.23 (nominal p 0.043, padj 0.80)", "proximal_spp1_partner_expression.tsv"),
 ("negative", "states", "Homeostatic genes (P2ry12, Tmem119, Sall1, Cx3cr1, Gpr34) unchanged; core DAM genes Trem2, Tyrobp, Cst7, Itgax, Clec7a, Cd9 flat; no global state transition", "DAM_component_uncoupling_gene_level.tsv"),
 ("negative", "H3", "FA synthesis, TG synthesis, lipid-droplet coat, phospholipid, sphingolipid de novo synthesis, mitochondrial/peroxisomal FAO, PPAR targets and ferroptosis defence modules unchanged", "lipid_metabolism_modules.tsv"),
 ("weak-hit", "H3", "Two lipid modules reach nominal significance only (reported in final report Q4 items 5-6): ferroptosis/peroxidation DRIVERS (Acsl4, Alox5, Ncoa4) lower by fry p 0.013 / roast p 0.016 though GSEA family FDR 0.44; sphingolipid catabolism lower (NES -1.82, gsea p 0.006, family FDR 0.075, camera p 0.38)", "lipid_metabolism_modules.tsv"),
 ("weak-hit", "states", "Lipid-droplet microglia signatures are GSEA-FDR-significant decreases but fry/roast n.s., and they share genes with the APOE/lipid-DAM set (reported in final report Q4): LDAM (NES -1.74, family FDR 0.013) and ACSL1+ LD microglia (NES -1.90, family FDR 0.002); both fry/roast n.s. The narrower lipid-droplet-coat gene module is unchanged (NES -1.36, p 0.14)", "microglial_state_signatures.tsv"),
 ("unexpected", "technical+biological", "The glucocorticoid/GR axis is the largest-effect module in the dataset (mean log2FC +0.80, NES +1.93, family FDR 0.001; GR footprint ULM t +5.43, FDR 6.8e-7, tied with SREBF2 as the strongest footprint). It is higher in 2 of 3 Spp1 mice (5 and 6), and its largest genes Ddit4 and Klf9 are carry-over-flagged while Fkbp5 and Tsc22d3 are intrinsic; treated as a stress/technical covariate rather than an SPP1 mechanism", "per_animal_module_scores.tsv; transcription_factor_activity.tsv"),
 ("negative", "IFN", "No interferon response change (Hallmark IFN-alpha NES -0.89; ISG footprint p 0.81)", "global_pathway_enrichment.tsv"),
 ("caveat", "all", "Sample-level camera (inter-gene correlation estimated) finds NO module or pathway at FDR < 0.05; preranked GSEA FDRs are anti-conservative", "camera_fry_roast_hypothesis_modules.tsv"),
 ("caveat", "all", "Module decreases are carried by 2 of 3 Spp1 mice (4 and 5) for DAM, lysosomal-protease and SREBP2 modules; mouse 6 (smallest knockdown, most carry-over) is NTC-like", "per_animal_module_scores.tsv"),
 ("caveat", "all", "Treatment is completely confounded with library quality (% unmapped, % assigned) and glial carry-over; cannot be removed statistically", "qc_metric_vs_treatment_CD11b.tsv"),
 ("caveat", "all", "Reverse causality: less diffuse amyloid could itself reduce DAM induction; RNA alone cannot order cause and effect", "-"),
 ("unexpected", "global", "ER-to-Golgi / COPII secretory transport and Hallmark protein secretion lower (camera p 0.0035 / 0.020; FDR 0.91 / 0.44, n.s.), among the lowest camera p-values of any pathway tested (the single lowest, GO structural molecule activity p 0.0022 up, is a carry-over/ECM term)", "global_pathway_enrichment.tsv"),
 ("unexpected", "technical", "Glucocorticoid stress genes (Fkbp5, Tsc22d3) higher in 2 of 3 Spp1 mice (5 and 6); cytoplasmic ribosome/pseudogene terms higher (library-quality axis)", "per_animal_module_scores.tsv"),
 ("unexpected", "intrinsic DE", "22 microglia-intrinsic genes pass FDR<0.05: 11 protein-coding (8 lower incl. Spp1, Ch25h, Chst1, Mrc2, Lat2, Mcoln3, H4c4, Fabp5; 3 higher: Gpr165 +1.32, Pmel +0.82, Lifr +0.52, sharing no pathway and unexplained) and 11 pseudogene/lncRNA loci (10 higher, on the library-quality axis)", "complete_differential_expression.tsv"),
]
pd.DataFrame(N, columns=["type", "hypothesis", "finding", "source_table"]).to_csv(P("results/contradictory_and_negative_findings.tsv"), sep="\t", index=False)
print(pd.DataFrame(rows)[["hypothesis", "classification", "ordinal_total_out_of_20"]])

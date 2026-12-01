# SPP1 silencing in 5xFAD microglia: mechanistic interpretation

**Dataset:** CD11b+ MACS-sorted brain myeloid cells (95.2-98.9% microglial RNA), 5xFAD males, 8 months; Spp1 L2-siRNA vs NTC siRNA (15 nmol ICV at 6 months), **n = 3 vs 3**.
**Contrast:** Spp1-siRNA vs NTC; positive = higher after Spp1 silencing.
**Companion documents:** `reports/01_initial_dataset_assessment.md` (design, QC, limitations), `reports/executive_summary.md`, `reports/analyses_not_performed.md`, `ANALYSIS_README.md` (file index and methods).

> **How to read the statistics.** Three tiers of evidence are reported throughout:
> 1. **Preranked GSEA** (gene permutation; NES, family-wise FDR) ranks pathways coherently but is anti-conservative here: it called 1,229 GO-BP terms at FDR < 0.05.
> 2. **Sample-level tests** (limma camera with estimated inter-gene correlation, fry, roast) respect the 3-vs-3 design. **Camera found no pathway or module at FDR < 0.05**; fry/roast give only nominal p-values for the modules below.
> 3. **Per-animal consistency**: how many of the three Spp1 mice fall outside the NTC range.
>
> Conclusions are therefore *directional and coherent but statistically modest*. Every module discussed was **frozen before enrichment** (commit 69f706a). Modules overlapping sets tested in earlier sessions are flagged in `gene_sets/hypothesis_gene_sets.tsv`.

---

## Q1. Dominant transcriptional consequences of Spp1 treatment
1. **Spp1 knockdown is real but partial.** CD11b+ Spp1 mRNA is -43% (log2FC -0.81, padj 1.7e-7), lower in all three mice (-42%, -50%, -36% vs the NTC mean, for mice 4, 5 and 6), robust to carry-over adjustment and leave-one-out.
2. **Most significant genes are not microglial.** Of 74 genes at FDR < 0.05, 52 are glial/vascular/BAM carry-over (Gpr37l1, Atp1a2, Slc1a2, Plp1, Mobp...). Every Spp1 sort carries more non-microglial RNA, and every Spp1 library has more unmapped and fewer assigned reads. Treatment is completely confounded with these technical axes.
3. **The microglia-intrinsic signal is a modest, coordinated decrease of a lipid/lysosomal/secretory arm of the DAM/MGnD programme.** 22 of the 74 FDR < 0.05 genes are microglia-intrinsic, and they split by direction: **8 protein-coding lower** (Spp1, Ch25h -30% padj 0.011, Chst1, Mrc2, Lat2, Mcoln3, H4c4, Fabp5 -19% padj 0.049) and **3 protein-coding higher** (Gpr165 +1.32, Pmel +0.82, Lifr +0.52), plus 11 pseudogene/lncRNA loci, 10 of them higher and track the library-quality axis. The three up-regulated protein-coding genes have no shared pathway membership and none belongs to a frozen module; they are reported as unexplained (`contradictory_and_negative_findings.tsv`). The coherent *directional* programme below therefore rests on module-level, not gene-level, evidence. Gpnmb (-40%, p 8e-4), Apoe (-22%, p 0.002), Cd63 and Igf1 move the same way. At module level the lower modules are:
   - DAM/MGnD/plaque-associated signatures (NES -2.0 to -2.4, with or without Spp1 in the set);
   - TREM2-dependent DAM targets (NES -2.39, family FDR 0.024);
   - lysosomal proteolysis, V-ATPase and CLEAR/TFEB targets (NES -2.1 to -2.3, family FDR 0.017);
   - sterol biosynthesis/SREBP2 (NES -2.14; ULM t -5.4);
   - ER-to-Golgi/COPII secretion (camera p 0.0035) and Hallmark protein secretion (camera p 0.020). These are among the lowest camera p-values of any pathway tested, though still far from significance after correction (camera FDR 0.91 and 0.44); the single lowest, GO structural molecule activity (p 0.0022, up), is a carry-over/ECM term.

   These module shifts survive removal of carry-over-sensitive genes and are **not** explained by dilution: carry-over adjustment *enlarges* them (Apoe -0.36 to -0.64; Gpnmb -0.74 to -1.38).
4. **No global state transition.** Homeostatic genes (P2ry12, Tmem119, Sall1, Cx3cr1, Gpr34) and core DAM/TREM2 genes (Trem2, Tyrobp, Cst7, Itgax, Clec7a, Cd9, Lpl) are flat, as are interferon, MHC-II, proliferation and inflammasome programmes.
5. **The largest-effect module in the dataset is a glucocorticoid/stress signature going up, not an SPP1 pathway.** `ST_glucocorticoid_stress` has mean log2FC +0.80 (largest of all 181 modules), NES +1.93, family FDR 0.001, and the GR target footprint is ULM t +5.43 (FDR 6.8e-7), essentially tied with SREBF2 as the strongest footprint in the analysis. It is higher in 2 of 3 Spp1 mice (5 and 6); its biggest genes Ddit4 (+2.14) and Klf9 (+0.81) are carry-over-flagged while Fkbp5 and Tsc22d3 are microglia-intrinsic. CONTEXT.md reports the same signature in both sorted fractions. It is treated here as a systemic-stress/handling covariate rather than an SPP1 mechanism, but it is the single strongest transcriptional difference between the arms and belongs in any summary of this dataset.
6. **Heterogeneity.** DAM, lysosomal-protease and SREBP2 module decreases are carried by **2 of 3** Spp1 mice (4 and 5). Mouse 6 has the weakest knockdown and the most carry-over and sits within the NTC range. V-ATPase, TREM2-ITAM-proximal and oxysterol modules fall below the NTC range in 3/3 (`results/network/per_animal_module_scores.tsv`).

## Q2. Which proximal SPP1-associated pathways are implicated?
- **Almost no SPP1 receptor or intracellular partner changes at mRNA level** (`proximal_spp1_partner_expression.tsv`): |log2FC| <= 0.26 and padj >= 0.79 for Itgav, Itgb1/3/5, Itga4/5/9, Cd44, Myd88, Irak1, Traf2, Traf3, Syk, Bcl6 and Trp53 (Itgb7 is +0.36 but too lowly expressed to test, 1.1 CPM; Pik3r1 +0.23, nominal p 0.043, padj 0.80). **Two listed intracellular partners do change**: Vim +0.41 (padj 0.007) and Epas1 +0.49 (padj 0.055). Both are flagged carry-over-sensitive and neither sits in a module that moves coherently, so they are reported but not interpreted as SPP1 mechanisms.
- Downstream, only **TREM2/SYK-associated output** is coherently lower: the TREM2-TYROBP-ITAM proximal module (fry p 0.010; 3/3 mice) and TREM2-dependent DAM targets. Integrin-FAK/Src (NES +0.7), class I PI3K-AKT (NES +0.5), MyD88-IRAK-TRAF6 (NES -1.1, n.s.) and CD44-hyaluronan (NES -1.65, fry p 0.037) give no coherent picture.
- Lack of partner mRNA change is **not** evidence against altered binding or activity. None of the documented SPP1 interactions has been established in AD microglia (`spp1_interaction_evidence.tsv`).

## Q3. Intracellular vs extracellular SPP1 mechanisms compatible with the data
siRNA removes both forms, so RNA-seq cannot assign the effect to one compartment.
- **Extracellular (sOPN to alphaV/beta1 integrins, CD44):** compatible. A reduced OPN ligand would not require receptor mRNA changes, and the decrease in the lipid-associated/secretory DAM arm fits OPN acting as an autocrine or paracrine amplifier of the plaque-associated programme (OPN+ CD11c+ microglia, Qiu 2023 PNAS; SPP1-dependent phagocytic states, De Schepper 2023 Nat Neurosci; *verify*).
- **Intracellular (iOPN to MyD88/TRAF3/p85alpha/SYK):** weakly compatible at best. The predicted transcriptional consequences (altered TLR/NF-kB priming, TRAF3-dependent type I IFN, p85alpha/BCL6) are absent: ISG footprint p 0.81, inflammasome modules n.s., BCL6 module n.s. The only intracellular-adjacent change is the modest TREM2-ITAM/SYK-output decrease.
- **Discriminating experiment:** recombinant sOPN rescue vs silencing-resistant iOPN re-expression, scored on Apoe/Gpnmb/Ch25h/SREBP2 targets and plaque-associated APOE.

## Q4. Which lipid classes and processes are implicated?
Ranked by evidence (`lipid_metabolism_modules.tsv`, Figure 5):
1. **Cholesterol biosynthesis (SREBP2 programme), lower.** Enzymes NES -2.14 (Sc5d -0.30, Fdps -0.29, Hmgcr -0.26, Cyp51 -0.26); regulators NES -1.81 (Insig1 -0.39, Ldlr -0.26). Camera p 0.14, fry p 0.09; 2/3 mice.
2. **Oxysterol (25-HC) synthesis, lower.** Ch25h -0.51 (padj 0.011, 3/3 mice); oxysterol enzyme module fry p 0.011.
3. **Lipid-associated DAM / APOE-lipoprotein output, lower.** Apoe, Gpnmb, Fabp5, Cd63; APOE-lipoprotein module intrinsic NES -1.91 (family FDR 0.011); EV biogenesis intrinsic NES -1.91.
4. **Lysosomal lipid processing and lipophagy, mildly lower** (NES -1.77; Npc1, Npc2, Hexb, Lamp2, Atg7). Camera n.s.
5. **Sphingolipid catabolism, lower** (NES -1.82, gsea p 0.006, family FDR 0.075; Hexb, Gm2a, Glb1), overlapping the lysosomal module.
6. **Ferroptosis/peroxidation drivers, nominally lower** (Acsl4, Alox5, Ncoa4; fry p 0.013, roast p 0.016) although GSEA family FDR is 0.44 and camera p 0.15. The opposing ferroptosis-defence module is unchanged, so this is a weak hint of less PUFA-peroxidation machinery, not a ferroptosis conclusion.
7. **Unchanged:** fatty-acid synthesis, TG synthesis, lipid-droplet coat gene module, phospholipid synthesis/remodelling, sphingolipid de novo synthesis, mitochondrial and peroxisomal FAO, PPAR targets, ferroptosis defence. Lipid-droplet mobilisation (Pnpla2, Mgll) leans up (NES +1.45, p 0.066; n.s.).

**Lipid-droplet microglia signatures, lower.** The published LDAM (NES -1.74, family FDR 0.013) and ACSL1+ LD-microglia (NES -1.90, family FDR 0.002) signatures both shift away from the lipid-droplet state, while the narrower lipid-droplet-coat *gene* module is unchanged (NES -1.36, p 0.14) and fry/roast are n.s. for both. These signatures contain APOE/lipid-DAM genes, so this is largely the same signal as item 3 rather than independent evidence about droplets.

These are transcript changes only: no lipid amounts, cholesterol flux or 25-HC levels are inferred.

## Q5. Synthesis, storage, mobilisation, oxidation or efflux?
**Sterol synthesis is most clearly affected (lower).** Storage leans lower (Soat1 -0.20, Plin2 -0.16; module NES -1.45, p 0.06), mobilisation leans higher (n.s.), oxidation is unchanged. **Efflux is ambiguous**: LXR targets are unchanged as a set (Abca1, Abcg1 flat; Pltp +0.64 is carry-over-sensitive) while Apoe, the main microglial efflux acceptor, is lower. The coherent reading is a **less lipid-loaded, less biosynthetically active plaque-associated microglial state**, not a switch from storage to oxidation.

## Q6. Uptake vs post-uptake processing
- **Uptake (Model A):** recognition receptors unchanged (scavenger, TAM, PS receptors, integrins); phagocytic-cup Arp2/3 and Rho-GTPase modules modestly lower (fry p 0.028/0.041). No evidence for *enhanced* uptake.
- **Post-uptake (Model B):** lysosomal proteolysis, V-ATPase and CLEAR targets are **lower** (family FDR 0.017; V-ATPase 3/3 mice). Endosome maturation, recycling, retromer, ESCRT, canonical autophagy and LAP/LANDO are unchanged.
- **Conclusion:** neither uptake nor degradation is transcriptionally enhanced. The "enhanced clearance" reading is not supported, and the lysosomal direction contradicts H2.

## Q7. Are inflammatory amyloid-seeding pathways altered?
Not detectably. Inflammasome sensors (NES -1.18, p 0.29) and assembly/pyroptosis (NES -0.58, p 0.94) are unchanged, as are Nlrp3, Pycard, Casp1 and Il1b. The higher NF-kB/TNF footprint (Hallmark NES +2.11) follows the ex vivo dissociation/IEG axis (also high in NTC-1) and is not interpretable as priming. ASC speck release and caspase-1 activity cannot be judged from RNA, so H5 is **indeterminate**, not disproven.

## Q8. Interferon and oxysterol pathways
Interferon: **unchanged** (ISG footprint p 0.81; IRM p 0.42; Hallmark IFN-alpha NES -0.89; TRAF3-TBK1-IRF NES +1.33, n.s.). Oxysterol: **Ch25h lower**. The proposed iOPN -> TRAF3 -> IRF -> IFNAR -> CH25H chain therefore breaks at the interferon step. Ch25h is better explained as part of the lipid-associated DAM/sterol programme than as an ISG in this context.

## Q9. Global suppression of DAM, or selective modification?
**Selective** (`DAM_component_uncoupling_summary.tsv`):

| Component | Change |
|---|---|
| Lipid/APOE arm | mean log2FC -0.26; 9/10 genes lower; 5 at p < 0.05 |
| Phagolysosomal arm | -0.11; 7/8 lower |
| Core TREM2/ITAM | -0.10; all small |
| Interferon arm | ~ 0 |
| Inflammatory arm | +0.16 (IEG-confounded) |
| MHC-II arm | +0.20 (n.s.) |
| Homeostatic | ~ 0 |

Signatures stay lower with Spp1 removed (DAM brief NES -2.21; DAM stage 2 -2.11; MGnD -2.01), so the effect is not driven by the target gene. Treatment **uncouples the lipid/lysosomal/secretory arm from DAM identity, interferon and inflammatory components.** Bulk data cannot say whether this means fewer DAM-like cells or a lower per-cell programme.

## Q10. Mechanisms that could explain reduced diffuse amyloid with preserved compact amyloid
- **(i)** Reduced APOE-rich lipid and secretory output of plaque-associated microglia, lowering the supply of APOE/lipid particles that promote seeding and growth of diffuse deposits (Model D).
- **(ii)** Reduced microglial sterol/oxysterol synthesis altering the local lipid milieu of nascent deposits (Model D, sterol arm).
- **(iii)** Reverse causality: an SPP1 effect outside the microglial transcriptome lowers diffuse amyloid, and the smaller DAM programme follows from reduced amyloid exposure.

Enhanced uptake (A), enhanced degradation (B) and enhanced extracellular proteolysis (F; protease module NES +1.68 but camera p 0.38) are not supported.

## Q11. Observations that contradict the preferred mechanisms
- **TREM2-output decrease vs compaction biology.** TREM2 deficiency reduces plaque compaction and increases diffuse, filamentous plaques (Yuan 2016 Neuron; *verify*). A weaker TREM2 programme would predict *more* diffuse amyloid, the opposite of the phenotype. Mechanism (i) therefore requires the lipid/APOE arm, not barrier function, to dominate diffuse-deposit formation; otherwise (iii) applies.
- **Lysosomal decrease** argues against any degradation-based explanation.
- **Statistical fragility:** no camera FDR-significant module; 2/3-mouse consistency for DAM and SREBP2 modules.
- **Technical confounding:** treatment coincides with library quality and carry-over. The intrinsic-gene analysis and the larger carry-over-adjusted effects argue against a pure artefact but cannot exclude one.
- **Interferon unchanged** removes support for the H6 route.
- **Partial loss of blindness.** 15 of the 136 H1-H9 modules overlap by >= 50% with gene sets tested in earlier sessions on this dataset, including two that carry the headline conclusions: TREM2-dependent DAM targets (93% overlap with a DAM set tested earlier) and cholesterol biosynthesis enzymes (68%). The CONTEXT.md handover also stated that Gpnmb, Ch25h, Apoe and Fabp5 were lower and that SREBP2 targets leaned down. Those specific directions were therefore known before freezing, even though the module definitions, the statistics and every result here were produced afresh. Per-module overlap and a blind/partly-seen/not-blind flag are in `gene_sets/hypothesis_gene_sets.tsv`. The genuinely blind findings are the lysosomal/V-ATPase/CLEAR decrease, the ER-to-Golgi secretory decrease, the absence of any interferon or inflammasome change, and the uncoupling pattern across DAM components.

## Q12. Most efficient discriminating experiments
Ranked (full list: `results/candidate_validation_targets.tsv`):
1. **Plaque-type-resolved histology of microglial APOE, GPNMB and CLEC7A coverage** (X-34-dense vs 6E10-only deposits), on existing tissue. Tests (i) vs (iii): less APOE per plaque-contacting microglion supports (i); coverage reduced in proportion to amyloid supports (iii).
2. **Sequential Abeta extraction (TBS/Triton/FA)** to see which amyloid pool falls (seeding/turnover vs fibril clearance).
3. **SPP1 protein forms**, to confirm protein loss and identify which form drops (full-length vs cleaved; secreted vs intracellular).
4. **Sorted-microglia lipidomics plus oxysterols** (free/esterified cholesterol, 25-HC, lipid droplets), testing the sterol arm.
5. **Lysosomal pH, cathepsin activity and Abeta pulse-chase.** Expected unchanged or reduced; a gain would reveal post-transcriptional compensation.
6. **sOPN rescue vs iOPN re-expression** (compartment test; needed for causal mediation).
7. **Replication with FACS-sorted P2ry12+ microglia and balanced library processing** (n >= 5 per arm) to break the quality/carry-over confound.

---

## Best-supported mechanisms

### Mechanism 1 (best supported): SPP1 sustains the lipid-associated secretory arm of plaque-associated microglia
- **Hypothesis.** OPN (most plausibly the secreted form, acting in an autocrine loop on plaque-associated microglia) amplifies the APOE/GPNMB/FABP5 lipid-handling and secretory arm of the DAM/MGnD programme. Removing it lowers microglial APOE/lipoprotein and secretory output at plaques, reducing nucleation and growth of APOE-dependent diffuse deposits while established compact cores persist.
- **Chain.** SPP1 down -> (alphaV integrin / CD44, or intracellular route; undetermined) -> lipid-associated DAM arm down (Apoe, Gpnmb, Fabp5, Cd63, Igf1) and ER-to-Golgi/COPII secretory capacity down -> less APOE-rich lipoprotein and vesicular cargo released near plaques -> less seeding/growth of diffuse deposits.
- **Supporting statistics.** Apoe -0.36 (p 0.002; -0.64 carry-over-adjusted); Gpnmb -0.74 (p 8e-4); Fabp5 -0.31 (padj 0.049); Cd63 -0.23 (p 0.005); APOE-lipoprotein module intrinsic NES -1.91 (family FDR 0.011); EV-biogenesis intrinsic NES -1.91 (FDR 0.011); ER-to-Golgi transport camera p 0.0035 (FDR 0.91, n.s.); Hallmark protein secretion NES -2.16, camera p 0.020 (FDR 0.44, n.s.); MGnD-without-Spp1 NES -2.01 (family FDR 0.001).
- **Literature.** Krasemann 2017 Immunity (APOE-dependent MGnD); Keren-Shaul 2017 Cell (DAM); Qiu 2023 PNAS and De Schepper 2023 Nat Neurosci (SPP1 in microglial phagocytic states); Marschallinger 2020 Nat Neurosci and Haney 2024 Nature (lipid-droplet microglia). All *verify*: journal servers unreachable.
- **Contradictory findings.** No camera-FDR-significant module; module shift carried by 2/3 mice; APOE reduction could equally follow from less amyloid (reverse causality); LXR efflux targets Abca1/Abcg1 unchanged, so this is not a general efflux change.
- **Alternatives.** Reduced DAM-like cell fraction rather than per-cell output; dilution by non-microglial RNA (argued against, since carry-over adjustment enlarges the effect).
- **Predicted protein/lipid changes.** Lower microglial APOE and GPNMB protein, especially in plaque-contacting cells; less lipidated APOE particle release; lower cholesteryl ester and lipid-droplet content in sorted microglia.
- **Falsifiable prediction.** In Spp1-siRNA brains, APOE immunoreactivity per plaque-associated microglion is lower, and the reduction is greater around 6E10+/X-34- diffuse deposits than around dense cores.
- **Most informative experiment.** Plaque-type-resolved APOE/GPNMB immunostaining with microglial coverage quantification, combined with sequential Abeta extraction.

### Mechanism 2: SPP1 supports microglial sterol and oxysterol synthesis
- **Hypothesis.** SPP1 loss lowers the SREBP2 sterol-synthesis programme and CH25H-dependent 25-hydroxycholesterol production, changing the sterol environment in which diffuse deposits form.
- **Chain.** SPP1 down -> less lipid-associated DAM/sterol demand -> SREBP2 target enzymes down and Ch25h down -> less local cholesterol/25-HC -> altered lipid milieu for Abeta nucleation and for APOE lipidation.
- **Supporting statistics.** Sterol biosynthesis enzymes NES -2.14 (family FDR 0.024; intrinsic FDR 0.011); SREBP2 regulators NES -1.81; SREBF2 footprint ULM t -5.4 (FDR 6.8e-7); Hallmark cholesterol homeostasis NES -1.56 (intrinsic -1.98); GO sterol biosynthetic process NES -2.19; Ch25h -0.51 (padj 0.011, 3/3 mice); Insig1 -0.39, Ldlr -0.26, Hmgcr -0.26.
- **Literature.** Nugent 2020 Neuron (TREM2 and microglial cholesterol metabolism); Horton 2002 J Clin Invest (SREBP targets). *Verify*.
- **Contradictory findings.** Camera p 0.14 for the enzyme module; Ldlr and Insig1 are themselves SREBP2 targets, so the "regulator" and "target" signals are not independent; no sterol measurement exists; interferon is unchanged, so the H6 route to Ch25h is unsupported.
- **Alternatives.** Sterol synthesis tracks DAM state generally rather than SPP1 specifically; reduced amyloid exposure lowers both.
- **Predicted changes.** Lower de novo sterol synthesis flux and lower 25-HC in sorted microglia, with little change in total cellular cholesterol.
- **Falsifiable prediction.** Deuterium-labelled sterol synthesis and LC-MS 25-HC are lower in Spp1-siRNA microglia; if 25-HC is unchanged, the oxysterol arm is refuted.
- **Most informative experiment.** Targeted oxysterol/sterol LC-MS on sorted microglia with parallel CH25H protein.

### Mechanism 3: SPP1 sustains TREM2-dependent DAM output without altering receptor-proximal components
- **Hypothesis.** SPP1 acts downstream of or in parallel with TREM2-TYROBP-SYK to sustain the transcriptional output of the TREM2 programme; silencing lowers that output while leaving receptor and adaptor expression intact.
- **Chain.** SPP1 down -> reduced amplification of TREM2/SYK-dependent transcription -> TREM2-dependent DAM target genes down -> lower lysosomal/CLEAR and lipid programmes.
- **Supporting statistics.** TREM2-dependent DAM targets NES -2.39 (family FDR 0.024; intrinsic FDR 0.016); TREM2-TYROBP-ITAM proximal module fry p 0.010, roast p 0.008, 3/3 mice below NTC range; DAM stage 2 without Spp1 NES -2.11; Trem2, Tyrobp, Syk, Plcg2, Inpp5d mRNA unchanged.
- **Literature.** Wang 2022 Cell and Ennerfelt 2022 Cell (TREM2/SYK in the amyloid response); Keren-Shaul 2017 Cell. *Verify*.
- **Contradictory findings.** The inhibitory ITIM/phosphatase module is **also** lower (fry p 0.005), so there is no activating-versus-inhibitory imbalance; camera n.s. (p 0.09-0.11); a weaker TREM2 programme predicts worse plaque compaction, which conflicts with the preserved-compact-plaque phenotype.
- **Alternatives.** Fewer DAM-stage-2 cells; reduced amyloid exposure as the upstream cause.
- **Predicted changes.** Unchanged TREM2 and SYK protein with lower pSYK or lower downstream transcriptional output upon TREM2 ligation.
- **Falsifiable prediction.** Phospho-flow after TREM2 or Clec7a stimulation shows reduced pSYK/pPLCG2 in Spp1-siRNA microglia; unchanged phosphorylation would place the effect downstream of receptor signalling.
- **Most informative experiment.** Phospho-flow on acutely isolated microglia with receptor-specific stimulation, plus TREM2-reporter transcriptional output.

### Mechanism 4 (must be excluded before the others): reverse causality
- **Hypothesis.** SPP1 silencing reduces diffuse amyloid through a route not visible in the microglial transcriptome (for example effects on other cell types, on extracellular OPN in the matrix, or on peripheral/border myeloid cells), and the dampened DAM-lipid programme is a *consequence* of less amyloid rather than its cause.
- **Why it is live.** Every module decrease reported here is proportional to the DAM programme as a whole, which is amyloid-driven. Nothing in a 2-month-post-injection snapshot orders cause and effect.
- **Falsifiable prediction.** If reverse causality holds, DAM programme reduction should scale with per-animal plaque burden; and at an early timepoint (for example 2 weeks after injection, before plaque load diverges) the lipid/sterol arm should already be lower if SPP1 acts upstream, but unchanged if it does not.
- **Most informative experiment.** A short-interval timepoint with matched plaque quantification per animal.

# Executive summary: SPP1 silencing in 5xFAD microglia (one page for the PI)

**What was analysed.** CD11b+ sorted microglia, 5xFAD males, 8 months, Spp1 L2-siRNA vs NTC (15 nmol ICV at 6 months), n = 3 vs 3. Hypothesis gene sets H1-H9 were frozen and committed before any enrichment result was computed.

**Does the knockdown work?** Yes, partially. Spp1 mRNA is **-43%** (padj 1.7e-7), the top gene genome-wide, lower in all three treated mice. Protein was not measured.

**The headline result.** Spp1 silencing does **not** flip microglia between states. Homeostatic genes (P2ry12, Tmem119, Sall1) and core DAM genes (Trem2, Tyrobp, Cst7, Itgax, Clec7a) are unchanged. What falls is one arm of the disease-associated programme:

| Lower after Spp1 silencing | Unchanged |
|---|---|
| Lipid-associated DAM genes: Apoe -22%, Gpnmb -40%, Fabp5 -19%, Cd63 (Igf1 too, but it is BAM-carry-over-flagged) | Core DAM genes Trem2, Tyrobp, Cst7, Itgax, Clec7a, Cd9 |
| ER-to-Golgi secretory transport (camera p 0.0035, among the lowest of any pathway; FDR n.s.) | Interferon, inflammasome, MHC-II, proliferation |
| Cholesterol synthesis (SREBP2 programme) and Ch25h (-30%, padj 0.011) | Fatty-acid synthesis, triglycerides, lipid-droplet coat genes, FAO, PPAR |
| Lysosomal proteases, V-ATPase, TFEB/CLEAR targets | Endosome maturation, recycling, retromer, autophagy, LANDO |
| Published lipid-droplet-microglia signatures (LDAM, ACSL1+), which overlap the APOE/lipid genes above | SPP1's own receptors and most intracellular partners (Vim and Epas1 are the exceptions; both carry-over-flagged) |

Besides Spp1, only seven microglia-intrinsic protein-coding genes reach FDR < 0.05 going down (Ch25h, Fabp5, Chst1, Mrc2, Lat2, Mcoln3, H4c4) and three going up (Gpr165, Pmel, Lifr, which share no pathway and are unexplained). The directional picture above is module-level evidence, not a long list of significant genes.

**The biggest single difference between the arms is not an SPP1 pathway.** A glucocorticoid/stress signature (Fkbp5, Tsc22d3, Ddit4, Klf9) is *up* with the largest effect size of any module tested (mean log2FC +0.80; GR footprint as strong as SREBP2), in 2 of the 3 treated mice, and the same signature appears in the astrocyte fraction. We treat it as a handling/systemic-stress covariate, not an SPP1 mechanism, but it is worth knowing before reading anything else.

**What this means for the amyloid phenotype.** The data are most consistent with **less APOE-rich lipid and secretory output from plaque-associated microglia**, which plausibly reduces seeding and growth of diffuse deposits while leaving established compact cores alone. They are **not** consistent with the simplest "better clearance" story: neither uptake receptors nor degradation machinery goes up, and lysosomal transcripts actually go down.

**Hypothesis verdicts** (`results/hypothesis_prioritization.tsv`):

| | Verdict |
|---|---|
| H3 lipid remodelling (sterol + lipid-DAM arm) | Moderate support |
| H1 SYK/TREM2-dependent coupling | Moderate support (output lower; receptor-proximal genes flat) |
| H4 substrate selection, H7 matrix/extracellular turnover, H8 metabolism, H9 other | Weak |
| H2 endolysosomal trafficking | **Contradictory** (lysosomal transcripts go down, not up) |
| H6 interferon-oxysterol axis | **Contradictory** (Ch25h falls, but interferon is entirely unchanged) |
| H5 inflammasome/seeding, Model E amyloid production | Indeterminate from RNA |

**Three caveats the result rests on.**
1. **n = 3 vs 3.** The best possible exact permutation p is 0.1. Sample-level tests (camera) give **no** pathway at FDR < 0.05; the clean-looking GSEA FDRs come from gene permutation and are optimistic.
2. **Treatment is completely confounded with technical quality.** Every Spp1 library has more unmapped reads, and the astrocyte, OPC, neuron and pericyte marker panels separate the arms completely (oligodendrocyte and BAM panels are higher on average but overlap). 52 of the 74 FDR-significant genes are carry-over. The microglia-intrinsic conclusions above survive this filter, and carry-over adjustment makes Apoe/Gpnmb effects *larger*, but the confound cannot be removed statistically.
3. **Reverse causality is not excluded.** Less amyloid would itself produce a smaller DAM programme. Nothing in a single 2-month timepoint orders cause and effect.

**The three experiments worth doing first.**
1. **Plaque-type-resolved histology** on existing tissue: microglial APOE/GPNMB per plaque-contacting cell, around diffuse (6E10+, X-34-) vs compact deposits. Distinguishes "microglia supply less seeding material" from "less amyloid, so less activation".
2. **Sequential Abeta extraction** (TBS / Triton / formic acid) to identify which amyloid pool actually fell.
3. **SPP1 protein** (secreted full-length vs cleaved vs intracellular) plus sorted-microglia **oxysterol/sterol LC-MS**, to confirm the knockdown at protein level and test the sterol arm directly.

**One caveat about independence.** The hypothesis gene sets were frozen and committed before any enrichment was run, but the handover notes for this session already stated that Gpnmb, Ch25h, Apoe and Fabp5 were lower and that SREBP2 targets leaned down, and 15 of 136 modules overlap sets tested earlier (TREM2-DAM 93%, cholesterol 68%). The lipid/sterol conclusions are therefore a confirmation, not an independent discovery. The genuinely new findings are the lysosomal/V-ATPase decrease, the secretory-transport decrease, and the absence of any interferon or inflammasome change.

**What could not be done here** (`reports/analyses_not_performed.md`): Reactome, KEGG, MSigDB mouse collections, CollecTRI/DoRothEA regulons and all published supplementary signature tables were unreachable from this container. GO came from the human annotation mapped by symbol; published signatures were reconstructed from main-text marker genes and are labelled as such. No animal-level pathology data were available, so no expression-to-phenotype association was tested.

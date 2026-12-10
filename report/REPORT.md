# Border-associated macrophages vs microglia in Alzheimer's disease: a donor-level comparison in VINE-seq (Yang et al. 2022), with SEA-AD validation

*2026-12-10. Every number traces to a file under `results/`, named inline. Support labels: **[data]** shown here with statistics; **[replicated]** also holds in SEA-AD MTG; **[literature]** from a cited source that was loaded and quoted; **[hypothesis]** a proposal to test.*

## 1. Summary
- **Shared donors explain most of the similarity.** In Yang et al.'s VINE-seq cohort, BAMs and microglia change in the same direction in AD (ρ = 0.56 over 918 genes). Because both come from the same donors, a diagnosis-shuffled null already gives ρ ≈ 0.41, so the AD-specific concordance is borderline (permutation p 0.05–0.08). No gene changes in opposite directions, and none is microglia-specific. Every interaction hit is a larger or BAM-only change [data].
- **The headline Yang pathway signal is not an AD response.** Yang's strongest signal is lower hypoxia / TNFα–NF-κB / IFN-γ activity with more homeostatic microglia in AD. It appears in all nine cell types, is unexplained by PMI, and *reverses* in SEA-AD (82 donors). It is a donor-group difference specific to that cohort [data; replicated as non-AD].
- **The cell-type divergence holds across cohorts at the program level** [replicated]. With AD, microglia gain lipid-processing and phagocytic programs more than BAMs: Sun 2023 MG4/MG5, PPARG, ACSL1. BAMs lose inflammatory and glycolytic programs (MG2, MG7, MG10, NF-κB) and gain homeostatic-marker genes relative to microglia (MG0 interaction NES +2.24 in Yang, +2.42 in SEA-AD).
- **Gene-level replication is modest.** BAM effects replicate better than microglial ones (ρ 0.40 vs 0.20 against SEA-AD ADNC); PSD3, RNF149, ACSL1, PPARG and APOE replicate [replicated].
- **Not supported by the data:** any perivascular mechanism among those proposed (clearance/ECM, antigen presentation, complement, iron/heme scavenging) shows an AD-specific BAM change at FDR<0.1. The broad "BAMs become microglia-like" shift seen in Yang does not replicate in SEA-AD.

## 2. Data and caveats
- **Cohort** [data]: GEO GSE163577 (Yang et al. 2022 *Nature*, VINE-seq), Cell Ranger filtered matrices for 25 libraries.
  - Hippocampus: 9 AD and 8 NCI donors. Superior frontal cortex: 4 AD and 4 NCI, all of them donors also sampled in hippocampus.
  - Donor metadata are joined from paper Supp. Table 1 (`data/processed/donor_metadata.tsv`; `notes/00_data_inventory.md`).
- **QC** [data] (`results/tables/01_qc_counts.tsv`): 319,449 nuclei → 314,176 after the paper's thresholds (200–5,000 genes, ≤5% mitochondrial) → 283,459 after scrublet doublet removal.
- **Myeloid cells** [data]: after sub-clustering and an off-target filter, there are 5,852 microglia, 962 BAMs, 593 T/NK and 149 monocytes (`01_nuclei_per_donor_region_celltype.tsv`).
  - Median per hippocampus donor: microglia 144 (AD) / 125 (NCI); BAM 30 (AD) / 42 (NCI).
  - With a ≥10-nuclei pseudobulk threshold, all 17 hippocampus donors are usable for microglia and 14 for BAMs (7 AD / 7 NCI).
- **Power** [data]: BAM pseudobulks are shallow, so only about 925 genes pass the expression filter (`filterByExpr`, min.count 5, user decision) vs about 3,760 for microglia. The hippocampus-only interaction test finds no gene at FDR<0.1. Both-region models (donor-blocked) are therefore the primary input for the BAM-vs-microglia comparison (user decision; `notes/decisions.md`).
- **Vessel-enrichment bias** [data; hypothesis]: VINE-seq enriches vascular nuclei, so myeloid nuclei are a small, vessel-proximal sample. Ambient vascular and glial RNA is a documented issue.
  - DecontX removes vascular genes but leaves MBP and GFAP mostly in place (`notes/01_annotation.md`).
  - Genes on the paper's non-myeloid marker list (Supp. Table 2) are flagged as ambient-prone and kept out of gene classes.
- **Batch** [data]: library-code prefixes 05 and H2004 are AD-only, which contradicts the paper's statement of balanced batches. Batch is therefore used only as a sensitivity covariate.
- **Software deviation**: the donor random effect is handled with limma `duplicateCorrelation` instead of `dream`, because the lme4 binary was ABI-broken and a source build was blocked (`notes/decisions.md`).

## 3. How similar are the responses?
- **Global correlation** [data] (`03_global_concordance.tsv`; figures `03_quadrant_scatter`, `03_global_concordance_null`): microglia vs BAM AD logFC correlation over 918 genes tested in both.
  - Spearman ρ = 0.557.
  - A permutation null that shuffles diagnosis across donors (500 draws) gives mean ρ 0.408 (sd 0.103), because both cell types come from the same donors.
  - One-sided p: 0.078 (logFC), 0.048 (moderated t), 0.050 (precision-weighted Pearson).
  - **Most of the apparent similarity is shared donor-level variation. The AD-specific excess is borderline.**
- **RRHO2** [data; descriptive, since its p-values ignore shared donors] (`03_RRHO2`): up–up overlap 263 genes, down–down 211, up–down 0, down–up 1.
- **Gene classes** [data] (`03_class_counts.tsv`, `03_class_robustness.tsv`; figures `03_upset`, `03_heatmap_top_genes`). Classes are defined by the both-region models and the interaction test.

  | class | n | still classed after ambient adjustment | same sign in hippocampus-only |
  |---|---|---|---|
  | concordant down | 20 | 95% | 100% |
  | concordant up | 10 | 70% | 100% |
  | BAM-specific | 3 | 100% | 100% |
  | other interaction | 3 | 100% | 100% |
  | microglia-specific | 0 | – | – |
  | discordant | 0 | – | – |
  | ambiguous | 16 | – | – |
  | ambient-prone (set aside) | 15 | – | – |

- **Sensitivity** [data] (`02_method_agreement.tsv`, `notes/02_de.md`): top-200 genes keep the same sign across DESeq2, raw counts, batch / contamination / ambient covariates and leave-one-donor-out in 99.5–100% of cases.

## 4. The concordant (shared) program
- **Genes** [data] (`03_gene_classes.tsv`):
  - **Concordant down** (20; 95% robust to ambient adjustment): SLC11A1, SRGN, F13A1, HIF1A, TBC1D14, MAP3K8, ACSL1, PPARD, TNFRSF1B, HCK, RBPJ, DENND3, RB1, PTK2, SIPA1L2, GOLGA4, MALAT1, PCNX1, FAM49A, VMP1.
  - **Concordant up** (10): HDAC9, ZNF804A, APOE, ARHGAP15, SFMBT2, OSBPL3, PLXDC2, ARHGAP24, DOCK8, EPB41L2.
  - BAM effect sizes are about 1.5× the microglial ones.
- **Pathways in Yang** [data] (`gsea/gsea_all.tsv`, `decoupler/decoupler_all.tsv`; figures `04_hallmark_nes`, `04_progeny_scores`, `04_signature_nes`):
  - All FDR<0.05 terms are negative: TNFα→NF-κB (microglia NES −2.41, BAM −1.97), hypoxia, mTORC1, IFN-γ, IL-4/13.
  - PROGENy hypoxia and NF-κB; CollecTRI HIF1A and JUN.
  - ORA of the concordant set: GO "inflammatory response" FDR 0.010.
- **This shared program is a donor-level effect, not myeloid-specific** [data] (`05_hallmark_all_celltypes.tsv`, figure `05_stress_programs_all_celltypes`):
  - The same programs are AD-down in endothelial cells, mural cells, fibroblasts, astrocytes, oligodendrocytes, OPCs and neurons (NES −1.5 to −3.2).
  - A stress score built from non-myeloid cells differs by diagnosis (p = 0.0018) but not by PMI or age.
  - The myeloid program survives adjustment for that score (`05_stress_adjusted_gsea.tsv`), so it is not fully captured by the measured proxy.
- **In SEA-AD the microglial direction reverses** [data] (`07_seaad_gsea.tsv`, figure `07_replication_programs`): hypoxia +2.08, IFN-γ +2.04, MG7 +3.20, MG0 −1.77. Donor-level hypoxia/NF-κB scores do not track ADNC (p 0.56–0.97), and pH/RIN barely affect them.
  - **Conclusion:** the Yang shared "stress-down" program should not be read as an AD response. Agonal conditions, tissue handling, or the specific make-up of Yang's NCI group are candidate explanations [hypothesis]; agonal records are not available for Yang.
- **What is shared and replicates** [replicated]:
  - APOE up in both cell types (Yang microglia +0.61, BAM +1.57; SEA-AD P 0.001 / 0.002).
  - HAM-up enrichment in microglia (Yang NES +1.89; SEA-AD +2.82); BAM is not testable in Yang.
  - Concordant-class genes keep their sign against SEA-AD ADNC: BAM 29/30, microglia 23/30.

## 5. Divergent programs
Every claim here rests on the celltype × diagnosis interaction test.
- **BAM-specific / interaction genes, Yang** [data] (`03_gene_classes.tsv`; donor-level plots `08_divergent_donor_genes`):
  - PSD3 (BAM −1.47, microglia −0.08), RAB31, AGFG1, RNF149, ZFAND3 are down mainly in BAMs; MGAT4A is up in BAMs.
  - All are robust to ambient adjustment, to the global-stress covariate and to removing BAM nuclei with microglial markers (BAM-strict, interaction ρ 0.96).
  - **In SEA-AD** [replicated / not replicated]: PSD3 (interaction ADNC P 0.017) and RNF149 (BAM ADNC P 0.031) replicate; RAB31, AGFG1, MGAT4A and ZFAND3 do not.
- **Microglia-biased lipid-processing program** [replicated]:
  - Yang: Sun MG4 is up in microglia (+2.73) but not significantly in BAMs (+0.98), interaction −1.62; leading edge PPARG, LIPA, MITF, CADM1, A2M.
  - SEA-AD: interaction −2.04 / −1.84; PPARG microglia up P 7.6e-05, interaction P 0.024; ACSL1 interaction P 0.0025.
  - The phagocytic MG5 program shows the same microglia bias in both cohorts (interaction −2.48 Yang; −2.28 / −1.87 SEA-AD).
- **BAM-biased loss of inflammatory/glycolytic programs and gain of homeostatic-marker genes** [replicated]:
  - Interaction NES MG7 −2.32 (Yang) vs −1.62 / −1.69 (SEA-AD); MG10 −1.54 vs −1.53; MG0 +2.24 vs +2.42 / +2.21.
  - TNFα→NF-κB interaction −1.93 in Yang (FDR 0.01); NF-κB is BAM-down with ADNC in SEA-AD (−1.63).
- **Broad BAM→microglia identity convergence** [data; not replicated] (`08_bam_identity.tsv`, `07_seaad_identity.tsv`):
  - In Yang, BAM AD effects anti-correlate with baseline BAM identity (ρ −0.37). This holds against an independent SEA-AD baseline (−0.35), and AD BAM pseudobulks carry more microglial-marker RNA (p = 0.012).
  - In SEA-AD, with an independent baseline, it is absent (ρ 0.01).
  - Cause is unresolved: ambient microglial RNA in VINE-seq AD libraries vs biology [hypothesis].
- **Discordant and microglia-specific genes:** none at FDR<0.1 [data].

## 6. Perivascular niche
- **Vascular cells share the donor-level stress shift** [data] (endothelial hypoxia NES −2.74, mural −2.05, fibroblast −2.16; `05_hallmark_all_celltypes.tsv`). Because the shift is not AD-specific (see §4), it cannot be used to couple BAM and vascular AD responses.
- **Communication** [data; descriptive] (`05_liana_differential.tsv`, `05_changed_lr_pairs.tsv`, figures `05_changed_lr_pairs`, `05_receiver_comparison`):
  - 16 of 1,161 myeloid-involving ligand–receptor pairs change on both sides (nominal P<0.05, uncorrected).
  - Most are driven by the APOE increase (microglia/BAM APOE → SORL1, LRP4, LRP6).
  - The BAM NAMPT → INSR / integrin pairs on vascular cells rest on an ambient-prone ligand.
  - No receptor differs between BAM and microglia receivers at interaction FDR<0.1. The strongest are TGFBR1/2 (microglia ↑, BAM ↓; FDR 0.16) and ABCA1 (BAM ↓; FDR 0.16).
- **Expected perivascular routes are present at baseline** but not AD-changed: endothelial VEGFC → BAM LYVE1, and BAM MRC1 → PTPRC.
- **Assessment:** the data give no evidence for AD-specific remodelling of BAM–vascular signalling. Power is the main limit, since BAM pseudobulks cover about 925 genes.

## 7. Model for disease progression
Each candidate axis from the brief, assessed against the data (`08_axes_genesets.tsv`, `08_axes_genes.tsv`, figure `08_axes`). None of the axis gene sets reaches FDR<0.1 in either cell type or the interaction in Yang.
- **Perivascular clearance / ECM / phagocytosis:**
  - Not supported as a BAM-specific AD change. Phagocytosis/endocytosis NES is −1.2 to −1.6 in both cell types, n.s.
  - CD163 is down in BAMs (−1.01, FDR 0.079) and F13A1 is down in both cell types.
  - The *replicated* phagocytic program (Sun MG5) rises in microglia more than in BAMs. If anything, clearance capacity shifts toward the parenchymal side [replicated; interpretation hypothesis].
- **BBB / antigen presentation / chemokines:** not supported. MHC-II and antigen-presentation sets are flat or n.s.; chemokine genes (CCL3, CCL4, CXCL8) are below the expression filter in both cell types [data].
- **Lipid / APOE / lysosome:** the best-supported axis.
  - APOE rises in both compartments [replicated].
  - The lipid-processing program (MG4, PPARG, LIPA) and ACSL1 rise preferentially in microglia [replicated].
  - BAM ABCA1 falls only in Yang (interaction FDR 0.16; not replicated).
  - Lysosomal and cathepsin genes (CTSB) are mildly down, n.s.
- **Complement / synapse:** C1Q/C3 are flat in microglia (all P > 0.4) and untestable in BAMs. Not supported [data].
- **Iron / heme scavenging (CD163, HMOX1):** opposite to the leak hypothesis. CD163 (BAM), HMOX1 and FTH1 (microglia) are *down* in AD in Yang, in line with the non-AD stress shift [data].

**Proposed model** [hypothesis]: in AD, the parenchymal microglial response is dominated by APOE-linked lipid-processing and phagocytic programs. Perivascular BAMs share the APOE increase, but relative to microglia they lose inflammatory and glycolytic activity and do not mount the lipid-processing program. The data do not support a strong AD-specific perivascular clearance, BBB or iron-scavenging response in BAM transcriptomes.

**Experiments to test this** [hypothesis]:
1. Multiplexed RNAscope or IHC on AD and control cortex: LYVE1/CD163 (BAM), P2RY12 (microglia), with PPARG, LIPA and PSD3. Quantify by distance to vessels and to amyloid plaques or CAA-positive vessels. Prediction: PPARG/LIPA⁺ cells are parenchymal and plaque-proximal; BAM PSD3 is lower in AD; BAMs do not show the increase.
2. Spatial transcriptomics (e.g. Xenium or CosMx with a custom panel covering Sun MG0/MG4/MG5/MG7 markers) on matched sections. This would test whether BAMs adjacent to CAA-positive vessels lose the MG7/MG10 programs and whether the MG4 program is restricted to parenchyma.
3. Re-processing of VINE-seq-like data with raw droplet matrices (CellBender/SoupX) and recorded agonal or pH data. This would settle whether the Yang stress shift and the BAM identity convergence are ambient or agonal artefacts.

## 8. Limitations
- **Sample size and power:** Yang has 17 donors and only 7 vs 7 hippocampus BAM donors. BAM pseudobulks cover about 925 genes, so many perivascular candidate genes (chemokines, MHC-II, C1Q in BAMs) cannot be tested.
- **Cohort confounding:** the AD and NCI groups in Yang differ in a whole-tissue stress state that doesn't replicate in SEA-AD. Agonal factors, pH and RIN aren't available for Yang. Inferred batch prefixes are partially confounded with diagnosis.
- **Ambient RNA:** raw droplet matrices aren't on GEO, so SoupX/CellBender weren't possible. DecontX leaves glial transcripts behind. The Yang BAM identity convergence may be ambient.
- **Statistics:** donor random effects use limma `duplicateCorrelation` instead of `dream` (a lme4 build issue). The permutation null holds the within-donor correlation fixed.
- **Validation design:** SEA-AD differs in region (MTG), technology (non-vascular-enriched 10x v3.1 + Multiome), and AD definition (ADNC + dementia vs clinicopathological). BAM calls rest on the SEA-AD supertype Micro-PVM_1. The SEA-AD pseudoprogression score isn't in the release.
- **Signatures:** DAM stage 1/2, ARM, and the Van Hove / Jordão BAM subset programs couldn't be retrieved from original sources, so they weren't used. BAM LYVE1⁺ vs MHC-II⁺ substates couldn't be resolved (median 3–5 nuclei per sample).
- **Communication:** ligand–receptor inference is co-expression-based and non-spatial. The differential screen is uncorrected.
- **Cortex and progression:** cortex has 4 + 4 donors, so the region interaction is underpowered. Progression analyses (amyloid-positive NCI, Braak) are descriptive.

## 9. Methods
Scripts are numbered in `scripts/` (01–54, plus 30–34 for SEA-AD). Environments: `env/requirements.txt` (Python 3.13.18, pip) and `env/environment-r.yml` + `env/environment-r.lock.txt` (R 4.4.3, conda-forge/bioconda via micromamba); RRHO2 from GitHub commit 9d8de398 (`env/r_github_packages.txt`).

1. **Data**: GEO GSE163577 processed matrices (MD5 `data/raw/GSE163577/MD5SUMS.tsv`); paper supplements (MOESM1–3) for metadata, QC thresholds and marker lists.
2. **QC and integration**: scanpy 1.13.0. Paper thresholds (200–5,000 genes, ≤5% mito). Scrublet 0.2.3 per library, with a median-threshold fallback for 3 libraries where the automatic threshold failed. Normalise / log1p, 3,000 batch-aware HVGs, 40 PCs, Harmony (harmonypy 2.1.0) on library, Leiden 1.0 (leidenalg 0.12.0).
3. **Myeloid annotation**: immune clusters re-clustered (2,000 HVG, 30 PCs, Harmony, Leiden). Clusters labelled from marker-panel % expression; doublet or unclear subclusters excluded. Nucleus-level off-target rule: ≥2 genes of one off-target panel.
4. **Ambient correction**: DecontX (celda 1.22.0) per library with global Leiden clusters as z. Ambient-prone gene flag from paper Supp. Table 2.
5. **Pseudobulk DE**: sum of decontX counts per donor × region × cell type (≥10 nuclei). edgeR 4.4.0 `filterByExpr` (min.count 5) and TMM; limma 3.62.1 `voomWithQualityWeights`; `~ diagnosis + sex + age_z` (hippocampus) and `+ region` with donor blocking via `duplicateCorrelation` (both regions). Interaction `~ celltype * diagnosis + covariates`, donor-blocked, on genes kept in both cell types. BH FDR within each model.
   - Sensitivities: DESeq2 1.46.0, MAST 1.32.0 (paper settings, cell-level, pseudoreplicated, shown for comparison only), raw counts, batch / contamination / ambient / global-stress covariates, min.count 10, leave-one-donor-out, and BAM-strict (BAM nuclei with any microglial marker removed).
6. **Concordance**: Spearman and precision-weighted Pearson; permutation null shuffling diagnosis across donors (500 draws; duplicateCorrelation consensus fixed at its observed value); RRHO2 (hypergeometric, step 10, descriptive). Gene-class rules in `notes/decisions.md` (Q = 0.1, nominal 0.05, |log2FC| < 0.5 with the CI covering 0 for "unchanged in the other cell type").
7. **Pathways**:
   - fgsea 1.32.2 (multilevel, eps 0) on moderated t. MSigDB 2026.1.Hs via msigdbr 26.1.1: Hallmark, Reactome, GO:BP, KEGG_MEDICUS, WikiPathways; sizes 15–500; BH within model × collection.
   - ORA with clusterProfiler 4.14.0 against the 918-gene both-tested background; GO terms simplified by Wang similarity at 0.7.
   - decoupler 2.3.1 ULM with CollecTRI and PROGENy top-500 (OmniPath, frozen copies in `resources/networks/`).
   - Curated signatures only from original supplementary files (`resources/signatures/PROVENANCE.md`). Mouse genes mapped with MGI HOM_MouseHumanSequence one-to-one orthologues. fgsea minSize 5; BH within model.
8. **Communication**: LIANA+ 2.1.2 consensus resource. `rank_aggregate` (1,000 permutations; ≤2,000 nuclei per type, balanced across donors) and `df_to_lr` on the both-region pseudobulk DE of all 9 cell types. Non-myeloid cell types are labelled from global clusters (`scripts/config/global_celltype_calls.json`) and get pseudobulk DE with the same design.
9. **Validation**: SEA-AD MTG 2026-06-22 per-donor objects streamed from the public S3 bucket; the immune subclass is kept, with raw UMIs (`data/raw/seaad/manifest/` records key, bytes and ETag).
   - Micro-PVM_1 = BAM; Micro-PVM_2/2_1/2_3/3 = microglia (marker review in `notes/decisions.md`).
   - Donor pseudobulk with the same limma-voom pipeline. Binary AD (ADNC Intermediate/High + dementia) vs CTRL (Not AD/Low + no dementia), and the ADNC trend; covariates sex, age, PMI, multiome fraction (± pH, RIN).
   - The interaction uses donors with both cell types, donor-blocked.
   - The identity-convergence test uses an independent baseline to avoid regression to the mean.
10. **Figures**: matplotlib 3.11.2. Every figure is saved as PDF + PNG and has a TSV of the plotted values under the same name in `results/tables/`.


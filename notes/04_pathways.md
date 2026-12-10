# Phase 4 checkpoint — pathways, signatures, regulators (2026-12-10)

Primary input is the both-region donor-blocked models; the hippocampus-only fits replicate unless noted. All results are [data] unless labelled.

| analysis | location |
|---|---|
| GSEA | `results/tables/gsea/gsea_all.tsv` (fgsea on moderated t; MSigDB 2026.1.Hs: H, Reactome, GO:BP, KEGG_MEDICUS, WikiPathways; BH within model × collection) |
| ORA | `results/tables/ora/ora_all.tsv` |
| curated signatures | `results/tables/signatures/signature_gsea.tsv`, `signature_class_overlap.tsv`, `signature_mapping.tsv`; sources and md5 in `data/raw/signatures/PROVENANCE.md` |
| TF / pathway activity | `results/tables/decoupler/decoupler_all.tsv` (CollecTRI and PROGENy, OmniPath 2026-12-10; md5 below) |
| PMI / confound check | `results/tables/04_stress_score_samples.tsv`, `04_stress_score_models.tsv` |

## Signature availability (README list)
- **Obtained from the original supplements:**
  - HAM up/down (Srinivasan 2020, Data S3)
  - MGnD up/down (Krasemann 2017, Table S1; up/down encoded by font colour, matching the 28/68 counts in the text)
  - Keren-Shaul 2017 DAM vs homeostatic overall list (Table S2, 500 genes)
  - Sun 2023 state markers MG0–MG12 (Table S1)
  - Olah 2020 clusters 1–9 (Suppl. Data 5)
  - Bellenguez 2022 loci (Supp. Tables 5 and 20)
- **Not obtained:**
  - DAM stage 1 vs stage 2 split (defined in main Fig. 6, not in a table)
  - ARM (Sala Frigerio 2019; the gene list is not in the supplement)
  - Van Hove 2019 and Jordão 2019 BAM programs (nature.com / science.org blocked by site bot checks)
  - Drieu 2022 (example genes only)
  
  No list was reconstructed from memory. There is therefore **no external BAM-subset signature**: the LYVE1⁺ vs MHC-II⁺ BAM question can't be scored against published programs.
- Mouse lists are mapped with the MGI HOM_MouseHumanSequence.rpt, one-to-one orthologues only (md5 f471a8cd9809b4167b9f4bc2937c9ac2).
- State and cluster labels come from the papers' own text: `sun2023_microglia/state_labels_from_text.tsv`, `olah2020_microglia/cluster_labels_from_text.tsv`.

## Themes

### T1. Stress / inflammatory-activation programs are *lower* in AD in both cell types
- **GSEA:** every term with FDR<0.05 is negative.
  - Microglia: TNFα→NF-κB (NES −2.41), hypoxia (−2.22), IL-4/IL-13 signalling (−2.14), mTORC1 (−2.01), IFN-γ response (−1.98), apoptosis, IL2-STAT5.
  - BAM: TNFα→NF-κB (−1.97), inflammatory response (−1.85).
- **decoupler:**
  - PROGENy: microglia hypoxia (score −9.2, FDR 1e-17), NF-κB (−6.6), TNFα (−5.0); BAM NF-κB (−4.4, FDR 0.003).
  - CollecTRI: microglia HIF1A (−5.5, FDR 0.006), JUN (−4.9, FDR 0.02).
- **Sun 2023 states:** down in both cell types are MG2 inflammatory I, MG5 phagocytic, MG6 stress-related, MG7 glycolytic and MG10 inflammatory III (NES −1.4 to −3.2, all FDR<0.1).
- **Olah 2020:** cluster 5 (CD83⁺ cytokine-signalling, CREB/ATF) is down in microglia (−1.60) and BAM (−1.72).
- **Gene level:** the concordant_down class (HIF1A, MAP3K8, TNFRSF1B, SLC11A1, SRGN, HCK, PPARD); ORA GO:BP "inflammatory response" FDR 0.016 (8/18 genes).

### T2. Homeostatic and AD-microglia programs are *higher* in AD
- Sun 2023 **MG0 homeostatic** markers are up in microglia (NES +2.39) and BAM (+2.31). Leading edge: HDAC9, P2RY12, SORL1, DOCK8, CPED1, …
- **HAM-up** (Srinivasan 2020) is up in microglia (NES +1.89, FDR 0.005; only 8 of the 45 genes are in our universe: FOXP1, IL15, APOE, PLXNC1, GYPC, DPYD, PTPRG). It can't be tested in BAMs (<5 genes in the universe).
- Sun 2023 **MG4 lipid-processing** is up in microglia (+2.73; PPARG, LIPA, MITF, CADM1, A2M) but not significantly in BAM (+0.98). The interaction model gives NES −1.62 (FDR<0.1), so this is a microglia-biased lipid program.
- Mouse DAM (Keren-Shaul overall list) and MGnD show **no** enrichment in either cell type.

### T3. BAM-amplified downregulation
- In the interaction model, TNFα→NF-κB is more negative in BAMs (NES −1.93, FDR 0.01), as are Sun MG5 (−2.48), MG6 (−1.66) and MG7 (−2.32).
- In the same model, Sun MG0 homeostatic (+2.24) and Olah cluster 2 (+1.76) are *more up* in BAMs. Overall, the AD shift along the homeostatic-up / stress-down axis is larger in BAMs, except for the lipid-processing MG4 program, which is microglia-biased.
- Figures: `04_signature_nes`, `04_hallmark_nes`, `04_progeny_scores` (PDF+PNG, each with a data table of the same name).
- The interaction leading edges (RNF149, RAB31, AGFG1, NAMPT [ambient-prone], ACSL1, ABCA1, PPARD) overlap the Phase 3 BAM_specific / interaction genes.

### T4. GWAS
Bellenguez nearest genes and new-locus tier 1/2 genes show no enrichment in any model (all FDR > 0.2). Only ABCA1 falls in a Phase 3 class (ambiguous).

## Interpretation and caveats
- **T1 vs T2 is a strong single axis.** Relative to NCI, AD myeloid nuclei look *more homeostatic and less stress/hypoxia-activated*. Sun et al. 2023 instead reported homeostatic genes *down* in AD ("the homeostatic genes were significantly down-regulated in AD") [literature]. Our direction conflicts with that.
- **Candidate explanation: agonal / terminal-hypoxia state** [hypothesis]. Under it, the stress program would sit in the NCI donors (sudden or hypoxic death) rather than being suppressed in AD.
  - PMI doesn't explain it. PMI doesn't differ by group (AD vs NCI MWU p = 0.77) and doesn't predict the scores. Microglial hypoxia remains AD-down with PMI, age and sex in the model (coef −0.138, p = 0.009).
  - Agonal state, pH and RIN aren't available for this cohort.
  - SEA-AD records brain pH and RIN, so it can test this directly (Phase 7).
- The stress axis is shared by both cell types. That fits the Phase 3 finding that most microglia–BAM concordance is donor-level shared variation (null ρ ≈ 0.41).
- **ORA** on the small classes is weak. Apart from "inflammatory response" (concordant), the only hits are single-gene Hallmark overlaps in the 3-gene BAM set, which are uninformative.
- **Ambient:** the stress programs carry few ambient-prone genes in their leading edges; for example, the PROGENy hypoxia set has 4/114 ambient-prone targets.

Network md5s: collectri_human.tsv e0ad0ea0012e3e14a12d17a553b12086; progeny_human_top500.tsv 5d1975358680f52f95360f985386b01f.

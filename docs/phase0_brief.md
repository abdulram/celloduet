# Phase 0 brief — BAMs in Alzheimer's disease

*Status: draft for researcher approval · 2026-12-09*
*Companion files: [`phase0_literature_brief.md`](phase0_literature_brief.md) (cited, ~70 PubMed-verified references), [`phase0_dataset_scout.md`](phase0_dataset_scout.md) (dataset audit), [`decision_log.md`](decision_log.md), `results/phase0/` (LR-database coverage).*

Labels: **[E]** established · **[C]** contested · **[S]** our speculation · **[1]** single study. Citations below are short-form; full PMIDs and DOIs are in the literature brief.

---

## 1. What we know (one-page summary)

- **Origin and turnover.** Perivascular (PVM) and leptomeningeal macrophages are largely embryonically derived, specified postnatally in their niches, and replaced by monocytes only slowly. Dural and choroid plexus macrophages turn over faster **[E]** (Goldmann 2016; Utz 2020; Masuda 2022; Van Hove 2019).
- **Functions in the healthy brain.**
  - Perivascular macrophages regulate arterial motion and CSF flow through ECM remodelling **[1, strong]** (Drieu 2022).
  - In human and mouse, cMAF drives an IGF1 program in PVMs that acts on endothelium **[1]** (Brioschi 2026, *Cell*).
- **AD and CAA — protective or harmful?** **[C]**
  - **Harmful:** PVMs produce ROS through CD36/Nox2 and cause neurovascular dysfunction (Park 2017; Faraco 2016; Uekawa 2023).
  - **Protective:** PVMs clear vascular Aβ and limit CAA (Hawkes 2009, and others).
  - Brioschi 2026 reports that the cMAF/IGF1 response rises in human AD PVMs but is lost in APOE4 carriers **[1]**.
- **SPP1 (researcher's priority).**
  - In AD mouse models, SPP1 comes mainly from PVMs. It drives microglial phagocytic states and synapse engulfment, and Spp1 deletion prevents synapse loss **[1, strong; genetic]** (De Schepper 2023). The microglial receptors they inferred are **αvβ1 and αvβ5 integrins plus TGFBR, not CD44**.
  - SPP1 marks AD-associated microglial states in humans **[E]** (Sun 2023; Lopes 2024).
  - Lecanemab induces SPP1 in xenografted human microglia **[1]** (Albertini 2026).
  - SPP1's cellular source differs between species: perivascular fibroblasts in mouse, myeloid cells and oligodendrocytes in human (Yang 2022) **[C]**.
- **ARIA.** Anti-amyloid antibodies bound to CAA activate complement, and PVMs co-localise with complement-decorated CAA in mice **[1]** (Bathini 2026). We found no primary human evidence that PVMs *cause* ARIA.

## 2. Operational definitions (proposed)

| Population | Positive markers (RNA) | Must be low / absent | Spatial requirement | Reliability flags |
|---|---|---|---|---|
| **PVM, human** | MRC1, CD163, LYVE1, F13A1, SIGLEC1, MS4A7, MAF; ≥ 3 of these | P2RY12, TMEM119, CX3CR1 | Within one cell diameter (~10 µm) of a vessel (CLDN5/PECAM1 endothelium or PDGFRB/ACTA2 mural cells) | In SEA-AD snRNA-seq this is **supertype Micro-PVM_1** (verified from the model intercepts: BAM markers about −5 to −8 log-scale vs microglial markers about −10 to −13). BAM-like microglia near plaques gain CD163, MRC1 and HLA-DR (Sanchez-Molina 2026), so **RNA markers alone are not enough in diseased tissue**: require microglial markers to be low *and* a vascular position. |
| **Leptomeningeal BAM, human** | Same core set, plus COLEC12 | as above | On the pial surface, outside the glia limitans | Usually lost or under-sampled in parenchymal dissections. snRNA-seq cannot tell it apart from PVM unless the meninges were sampled (Kearns 2023). |
| **PVM / leptomeningeal BAM, mouse** | Mrc1, Lyve1, Cd163, Pf4, F13a1, Ms4a7, Siglec1, Folr2; MHC-II-high subset (H2-Aa, Cd74) vs LYVE1-high subset | P2ry12, Tmem119, Sall1, Hexb | as above | Pf4 is also expressed by megakaryocytes and platelets in blood. |
| **Monocyte-derived macrophage** | CCR2, CD14, S100A8/9 (mouse Ly6c2, Ccr2, Plac8) | — | Intravascular vs perivascular position matters | Only small numbers in AD parenchyma. |
| **Microglia (exclusion set)** | P2RY12, TMEM119, CX3CR1, SLC2A5, ADGRG1 | — | — | These markers are lost in activated (DAM) microglia, so a missing microglial marker alone does not prove a cell is a BAM. |

**Platform-specific caveats.**
- **snRNA-seq:** BAM capture is low (SEA-AD merges microglia and PVM into one "Micro-PVM" family).
- **Spot-based data (Visium):** a 55 µm spot mixes a PVM with endothelium and astrocyte end-feet, so we would need deconvolution, and even then the identity gate is weak.
- **Imaging panels:** the gene panel decides everything. The only reachable human spatial dataset, the SEA-AD caudate Xenium (464 genes), has LYVE1 but **lacks SPP1, MRC1, CD163, F13A1, P2RY12, TMEM119, CX3CR1 and CSF1R**, so it cannot pass the identity gate.

## 3. LR database: CytoSignal's default does not cover our biology

Reproducible check: `scripts/phase0/lr_db_coverage.R`; output in `results/phase0/`.

- CytoSignal v0.5.1 scores **863 of the 1,396** CellPhoneDB v2 interactions. It drops every pair in which neither partner is flagged as a receptor, which includes **all integrin pairs**. It also drops receptor–receptor pairs.
- As a result, SPP1 is scored only against CD44, PTGER4 and CCR8.
- Also not scored: CX3CL1–CX3CR1, CD200–CD200R1, ANGPT2–TEK, VCAM1 and FN1/collagen with integrins.
- CellPhoneDB v2 has **no** APOE, C1Q or MHC-II–CD4 pairs at all.
- CellPhoneDB v5 adds SPP1–α4β1/α9β1/αvβ3, APOE/APP/CLU–TREM2, CX3CL1–CX3CR1 and CD200–CD200R1. However, it **drops SPP1–CD44** and still lacks **SPP1–αvβ1/αvβ5**, the pairs De Schepper implicate.

**Proposal:** build a project LR table = CellPhoneDB v5, plus SPP1–CD44 from v2, plus a small manually curated set: SPP1–αvβ1, SPP1–αvβ5, APOE–LRP1/LDLR, MHC-II–CD4 and C1Q–LRP1/CR3. Every manual pair needs a primary citation and a contact/diffusible label. CytoSignal will need a patch so that it accepts integrin complexes as receptors (its `recep_flag` filter). The same table goes to LIANA+/NicheNet, so the two methods disagree only in method, not in database.

## 4. Data situation

**Human data.**
- **SEA-AD Multiregion snRNA-seq is reachable and strong.**
  - 84 donors across 10 regions, staged by ADNC (High 42 / Intermediate 21 / Low 12 / Not AD 9).
  - CAA, APOE and post-mortem interval are recorded for every donor.
  - It has per-donor, per-region **local Aβ and local pTau** scores. In human tissue, these are the cleanest available substitute for the amyloid-vs-tau contrast you wanted.
  - The smallest useful file (the immune/microglia object) is 3.27 GB.
- **There is no reachable human spatial dataset with SPP1 and BAM markers on the panel.**
  - The SEA-AD MTG MERFISH (140 genes, 27 donors) is hosted only on brain-map/CELLxGENE, which this container cannot reach, and we have not checked its panel.
  - We found no public human spatial dataset of a primary tauopathy.

**Mouse data (fallback for the spatial gates).**
- Every candidate is on a host this container cannot reach.
- **Zeng 2023 (STARmap PLUS, TauPS2APP)** is the best fit for the identity and spatial gates:
  - The 2,766-gene panel holds every BAM marker plus Spp1, Cd44, Itgav/Itgb1/Itgb5, Apoe, Trem2 and C1q.
  - Plaques and tau tangles are imaged in the *same section*, so we could compare plaque-near and tangle-near BAMs within one animal.
  - But it has only **2 transgenic and 2 control animals per timepoint**, so it can generate hypotheses but cannot carry the disease gate.

**Integrity note.** SEA-AD publishes precomputed per-donor differential expression for Micro-PVM_1 against local Aβ and pTau, fitted on all 84 donors. While checking the dataset, I looked at about 18 genes in these files. Recorded honestly: SPP1 showed no consistent association. If we hold out SEA-AD donors, those precomputed outputs must not be used for discovery. See decision log F5.

## 5. Open questions and controversies (ranked by relevance to us)

1. Can PVM states be separated from BAM-like microglia in human snRNA-seq at all? **[C]** This bears on whether the identity gate can be passed without spatial or protein data.
2. Is PVM-derived SPP1 protective (Aβ clearance) or harmful (driving synapse engulfment), and does that depend on amyloid vs tau context? **[C]**
3. Is SPP1's PVM source conserved in human, given the fibroblast vs myeloid difference between species? **[C]**
4. Do APOE4 carriers lose PVM–vascular signalling (cMAF/IGF1, per Brioschi 2026) and gain SPP1/complement signalling? **[S]**
5. Do PVMs contribute to ARIA via complement on CAA? **[1 in mouse; no human data]**
6. Leptomeningeal vs perivascular: are they distinct states in AD, or one population in two places? **[C]**

## 6. Decisions for you

| # | Decision | My recommendation |
|---|---|---|
| **Q1** | **Spatial data.** No reachable human spatial dataset has SPP1 and BAM markers. Choose one: (a) let me request network access for the hosts that hold the data (brain-map.org / CELLxGENE for the SEA-AD MERFISH; Zenodo / Single Cell Portal for Zeng 2023); (b) download the files yourself and upload them; (c) run snRNA-seq only, with no spatial gate. | **(a)**. First check whether the SEA-AD MERFISH panel has SPP1 and the BAM markers. If not, use Zeng 2023 mouse STARmap as the spatial and identity arm (hypothesis-generating only, n = 2/group). |
| **Q2** | **Amyloid vs tau design in human.** Model local Aβ and local pTau as two continuous donor- and region-level covariates in the same donors, adjusting for each other, age, sex, PMI, APOE and chemistry. | Yes. Treat it as a partial separation, because the two covariates are correlated, and report that correlation. |
| **Q3** | **Locked hold-out.** Split the 84 SEA-AD donors about 2:1 into discovery and hold-out, stratified by ADNC, APOE4 and sex. Precomputed SEA-AD donor-level outputs are off-limits. Or use an independent cohort (ROSMAP/Mathys; currently on unreachable Synapse) as the hold-out. | Do the SEA-AD split now. Add ROSMAP as a second replication cohort if we get access. |
| **Q4** | **LR database.** Approve the combined project table (§3), including the CytoSignal patch for integrin pairs. | Approve. |
| **Q5** | **Leptomeningeal scope.** Human parenchymal snRNA-seq cannot reliably separate leptomeningeal BAMs from PVMs. Keep them as a pooled "BAM" population in human and separate them only where spatial position allows (mouse STARmap)? | Yes, pool them in human and separate them only by spatial position. |
| **Q6** | **Operational definitions (§2).** Approve, or edit the thresholds (≥ 3 BAM markers; ~10 µm from a vessel). | Approve as provisional; they are tuned in Phase 2 on healthy-tissue controls. |
| **Q7** | **Compute.** The SEA-AD immune object (3.3 GB) fits in this container (4 CPUs, 15 GB RAM). Full CytoSignal permutations on spatial data may not. Do you have an HPC we should target later? | Start here and move only if needed. |

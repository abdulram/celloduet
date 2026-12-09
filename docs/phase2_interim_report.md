# Phase 2 interim report: controls and calibration (2026-12-09)

Status: **paused for two researcher decisions.** Tasks 1 (reproduction) and 2 (LR table) are done. Task 3 (healthy-tissue controls) is half done. Task 4 (calibration) has its scripts written and data being extracted, with the heavy runs prepared for ACCRE. Details and file paths are in `docs/decision_log.md` (F14–F17).

## 1. CytoSignal reproduces the authors' published output: PASS
*Established, by our own run.*
- **Target:** the authors' Visium HD mouse embryo section D1 (GEO GSE291088). They validated **Spp1–Cd44** on it by proximity ligation (Liu et al. 2026, Fig. 4).
- **Reference:** the authors' own deposited CytoSignal object (Zenodo 14941008; md5 matched). Its exact parameters were read out of the object: CytoSignal **v0.2.1**, 16 µm bin coordinates, counts ≥ 50, significance thresholds 0.05/50/50. These are not stated in the paper.
- **Our run:** the authors' code at v0.2.1 (git `5704f98`) on the GEO data.
- **Results:**
  - Identical 92,644 locations.
  - Identical high-quality interaction sets: 371 diffusible, 61 contact, 60 same-spot.
  - Spp1–Cd44 scores are identical (max difference 4×10⁻¹⁷). Significant bins: 7,409 (theirs) vs 7,434 (ours), Jaccard 0.997.
  - Across all interactions, the median Jaccard of significant-bin sets is 0.97–0.99.
- **Not reproduced:** the PLA image benchmark itself (AUCs). It would need their image registration and the classifier from Supplementary Note 3.
- **Caveat:** we use v0.5.1 for our own runs, because it adds `formatLRDB` for custom databases. The reproduction validates v0.2.1. A v0.5.1-vs-v0.2.1 check on D1 is cheap and is queued.
- Files: `results/phase2/d1_reproduction/`, `scripts/phase2/reproduce_cytosignal_d1.R`.

## 2. Project ligand–receptor table v1: built
- **Size:** 1,722 interactions from CellPhoneDB v5, plus 6 curated pairs. Each curated pair has a primary binding reference checked on PubMed:
  - SPP1–CD44: Weber 1996, [10.1126/science.271.5248.509](https://doi.org/10.1126/science.271.5248.509)
  - SPP1–αvβ1 and SPP1–αvβ5: Hu 1995, [10.1074/jbc.270.44.26232](https://doi.org/10.1074/jbc.270.44.26232); Liaw 1995, [10.1172/JCI117718](https://doi.org/10.1172/JCI117718)
  - APOE–LRP1: Beisiegel 1989, [10.1038/341162a0](https://doi.org/10.1038/341162a0)
  - APOE–LDLR: Innerarity 1983, PMID 6313652
  - HLA-DR–CD4: Doyle & Strominger 1987, [10.1038/330256a0](https://doi.org/10.1038/330256a0)
- **SPP1 now has 6 receptors,** including 5 integrin complexes. CytoSignal's built-in DB drops all of these (F1). Our table loads through CytoSignal's own `formatLRDB()`, so no code patch is needed.
- **Left out on purpose:** C1q receptors (contested).
- *Contested:* SPP1–CD44 binding is reported to depend on CD44 splice variants, and RNA counts cannot resolve isoforms.

## 3. Healthy-tissue positive control: BAMs sit next to vessels. Failed first, passed after a pipeline fix
- **Data:** GSE335898, all 15 sections from 8 control donors.
- **First run: FAIL on the pre-stated rule.**
  - It failed because of a single section, 0079638_3.
  - Its BAM calls sit in patches with a **meningeal fibroblast** signature (ALDH1A2, CRABP2, COL1A1, FBLN1 enriched 3–6×). These are leptomeningeal BAMs, which are in our scope but are not expected to hug capillaries.
- **Fix:** split BAMs by niche, with one rule for all sections: arachnoid markers ALDH1A2 + CRABP2, per DeSisto 2020, [10.1016/j.devcel.2020.06.009](https://doi.org/10.1016/j.devcel.2020.06.009). Thresholds were not changed.
- **Second run: PASS.**
  - Parenchymal BAMs are a median 9.7–27 µm from endothelium, vs 37–68 µm for microglia, in all 8 donors.
  - Label-shuffle p < 0.01 in 15/15 sections.
  - Scrambled-coordinate negative control is null in 14/15.
- **Honest caveats:**
  - The fix was designed after seeing the failure (forking path).
  - 0079638_3 is still weak.
  - The meningeal label is crude (background).
- *Established (here and in the literature):* BAMs are perivascular.
- *New observation, single dataset:* in healthy human tissue, SPP1 RNA is detected in 12–36% of BAMs but 69–97% of microglia.
- Files: `results/phase2/gse335898_bam_vessel_*` (r1 = failed run, kept).

## 4. What blocks the rest of Phase 2
**(a) The ligand–receptor positive controls cannot be run on the dataset the frozen checker names (F15).**
- GSE335898's 300-gene panel fully covers only **6 of 1,722** interactions: APP–PLXNA4, EREG–EGFR, PDGFD–PDGFRB (±PDGFRA), SLIT2–ROBO1 and VEGFC–KDR.
- CSF1, IL34, CSF1R, PDGFB, CD44 and the αv/β1/β5 integrins are all absent.
- So G2's rule ("pick the radius that best recovers the §3 positive controls on GSE335898") cannot be executed. Options:
  1. **Mouse wild-type sections of GSE330686** (Xenium 5K; 1,023 interactions scorable, including CSF1/IL34–CSF1R and PDGFB–PDGFRB; 2 WT mice) for radius tuning and LR positive controls. Mouse gene names would need an explicit ortholog map (F2). **No Spp1 or Apoe on that panel.**
  2. **Substitute human vascular pairs on GSE335898** (PDGFD–PDGFRB, VEGFC–KDR). Pre-stated expectation: significant bins enriched in the 0–15 µm vessel band. This stays human, but these are not BAM signals.
  3. **Both** (recommended): choose the radius on option 1, and check that it behaves on option 2.
  Any of these is the one pre-data revision the frozen checker allows (§3 → v2).

**(b) ACCRE runs.**
- G4 calibration needs about 1,200 `dream` fits: 200 null splits plus 1,000 donor-level CPS permutations. That is hours per hundred fits here.
- SLURM array scripts are ready in `scripts/phase2/accre/`. You submit them; ACCRE isn't reachable from this container. The module-load line is a placeholder, because I don't know ACCRE's module names.
- A small pilot (about 5 iterations of each) will run here first, to make sure the pipeline works before you spend cluster time.

## 5. Other findings and changes to tell you about
- **Local CPS covers 9 regions, not LEC.** LEC PVM units (204 nuclei) can't enter the G4 model as frozen.
- **Data preparation for G4/G7 is in progress.** SEA-AD PVM and microglia data for the **61 discovery donors only** are being extracted region by region; hold-out donors are dropped before any expression is read. The frozen G1 single-nucleus filter is then applied (doublet < 0.3, ≥ 2 BAM markers, ≤ 1 microglial UMI). The batch covariate will be the library method (10x v3.1 / v3.1-HT / Multiome).
- **Environment change:** CRAN (`cloud.r-project.org`) was added to the environment, with your approval, to install CytoSignal's dependencies. `nebula` (used by CytoSignal's differential test) isn't on current CRAN. We don't need it: G4 uses `dream`.
- **My mistakes:**
  - Two compute mishaps: one out-of-memory kill from running two jobs together, and one run lost at the last step because the script didn't save before it. Both are fixed (sequential heavy jobs; checkpoint saves).
  - No result was affected.

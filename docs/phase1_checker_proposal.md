# Phase 1: the checker — FROZEN v1 (approved by the researcher 2026-12-09)

*FROZEN v1, 2026-12-09 (decision D12). A threshold changes only through a dated decision-log entry made **before** looking at any data it would affect. One exception was approved with the freeze: §3 calibration (null splits, scrambled sections, simulations, CytoSignal reproduction) may show that a threshold cannot hold its target FPR or power. Because calibration uses only null or simulated data, the threshold may then be revised once, recorded as v2, before any discovery test runs.*

## 0. What the checker has to work with (from Phase 0)

| Role | Data | What it can and cannot do |
|---|---|---|
| Disease statistics (discovery) | SEA-AD Multiregion snRNA-seq, **61 discovery donors** (hold-out of 23 locked) | **7,909 Micro-PVM_1 nuclei in total; median 63 per donor (range 12–389) and 10 per donor-region** (`results/phase1_pvm_counts.log`). Median 5,351 UMI per nucleus. The disease test must therefore be **donor-level pseudobulk pooled across regions**; region-by-region tests are underpowered. |
| Spatial, healthy human | GSE335898 Xenium (13 control donors, ~300-gene vascular panel, SPP1 on panel, no CD44 or integrins) | BAM identity and position, BAM–vessel signalling, positive controls. No disease contrast. |
| Spatial, tau model | GSE330686 Xenium 5K (P301S vs WT, 1 mouse per genotype per sex; no Spp1 on panel) | Description only (n = 1). |
| Spatial, human AD (marginal) | Zenodo 8206638 (6 AD donors, APOE3 vs APOE4, plaque stain) | Weak identity (CD163/LYVE1 only); no controls. |
| Spatial disease confirmation | Researcher's multiplex protein imaging | Only route to a spatial disease claim. |

**Consequence:** a hypothesis can pass every **computational** gate, but the spatial half of a disease claim can only be closed by multiplex imaging. The checker therefore has two levels:
- **Computationally supported:** passes gates G1–G7.
- **Confirmed:** also passes the imaging gate G8.

## 1. Gates (a hypothesis must pass all of them)

### G1 Identity: the cells really are BAMs
- **snRNA-seq.**
  - Start from the SEA-AD supertype **Micro-PVM_1**.
  - Keep nuclei that meet all three conditions: doublet score below 0.3; at least 2 of MRC1, CD163, LYVE1, F13A1, SIGLEC1, MS4A7 detected; at most 1 UMI summed over P2RY12, TMEM119 and CX3CR1.
  - Report the fraction kept per donor.
  - **Pass:** the result has the same sign, and at least 50% of the effect size, in both the supertype-only set and the marker-filtered set.
  - **Ambient-RNA check:** the effect must not be carried by genes that are higher in microglia (Micro-PVM_2/3) than in PVM by more than 4-fold (a typical contamination pattern).
- **Spatial (Xenium).**
  - BAM = at least 3 BAM markers (or at least 2 on panels that have only CD163/LYVE1) and 0 microglial markers.
  - The **PVM** label also requires an endothelial cell within 15 µm.
  - The **leptomeningeal** label requires a position at the pial surface where that is annotated; otherwise all BAMs are pooled (decision D9 / Q5).
- **Platform eligibility:** before a spatial dataset can be used, BAM markers must co-occur above chance at its level (obs/exp of at least 3 for at least one BAM marker pair, while a neuronal control pair stays at or below 1.5). This is the Phase 0 audit, `scripts/phase0/xenium_bam_check.py`.

### G2 Spatial: signalling sits in the right place
- **CytoSignal** runs on the eligible Xenium sets, using the project LR table (CellPhoneDB v5 + v2 SPP1–CD44 + curated SPP1–αvβ1/αvβ5 and the other pairs listed in the Phase 0 brief §3), with the integrin patch.
- **Mode:** each pair uses its database label (contact or diffusible). Pairs with no label default to diffusible and are flagged.
- **Radius:**
  - Do **not** use the 200 µm default.
  - Choose the diffusion radius from {15, 30, 50, 100, 200} µm on **healthy data only** (GSE335898): take the radius that best recovers the G2 positive controls (§3) while scoring no more than 5% of negative-control pairs as significant. Then freeze it.
  - Report results at the neighbouring radii as a sensitivity check.
- **Pass:**
  1. Spatial-FDR < 0.05 in BAMs or their immediate neighbours (CytoSignal permutation, 100,000 permutations), **and**
  2. **restricted permutation** p < 0.01. This shuffles cell identities only among cells in the same distance-to-vessel band (0–15, 15–50 and > 50 µm), so the null keeps tissue architecture (decision log F4).
  3. The effect must appear in **at least 2 sections from different donors**.
  - Section is never the unit for a significance claim.

### G3 Functional: receiving cells show a downstream programme
- The receiver must show a programme, not just receptor expression. Both of the following must hold:
  - **(a) Prior knowledge.** In snRNA-seq, the ligand ranks in the top 10% of NicheNet ligand activity (AUPR) for the receiver's disease-associated genes, **and** LIANA+ consensus aggregate rank ≤ 0.05 for the sender→receiver pair.
  - **(b) Data-driven agreement.** The CytoSignal signalling-associated genes (elastic net, cell type as covariate) for that pair on spatial data overlap the NicheNet top-250 predicted targets of the ligand: hypergeometric p < 0.01 **and** at least 5 shared genes.
  - Where the spatial panel is too small for (b) (e.g. GSE335898), (b) is replaced by the snRNA-seq receiver programme. The hypothesis is then marked "functional gate: prior-only".

### G4 Disease: association with AD stage or pathology, with the donor as the unit
- **Model.**
  - PVM pseudobulk per donor × region (summed counts; units with fewer than 10 nuclei are dropped).
  - Linear mixed model on voom/dream-weighted log-CPM (`variancePartition::dream`). Donor is a **random intercept** and region a fixed effect.
  - Covariates: age, sex, PMI, APOE4 carrier, 10x chemistry/library batch, and **local Aβ CPS and local pTau CPS entered jointly** (decision D9 / Q2).
  - Optional secondary terms: CAA score, Braak and Thal as ordinal.
- **Signalling-level test.**
  - Ligand (sender pseudobulk) and receptor (receiver pseudobulk) are tested separately.
  - The pair passes if **both** move in the predicted direction and **at least one** has FDR < 0.05, with |log2FC per SD of the covariate| ≥ 0.2.
- **Donor-structure check (must pass before any real test).**
  - Permute disease covariates **across donors** 1,000 times on the discovery set.
  - The empirical false-positive rate at nominal p < 0.05 must be ≤ 0.06.
  - A unit test confirms that the design matrix and random effect are at donor level (decision log F3).
- **Amyloid vs tau.** A claim of "amyloid-specific" or "tau-specific" also needs the difference between the Aβ and pTau coefficients to be significant (Wald p < 0.05). Their correlation is reported alongside.

### G5 Replication
- **Primary.**
  - The locked SEA-AD hold-out (23 donors), tested **once**, with the same model.
  - Pass: same direction, one-sided p < 0.05, and effect at least 50% of the discovery effect.
- **Secondary, to be called "cross-platform consistent" rather than replicated.**
  - Same direction of the corresponding spatial feature in at least one independent spatial set. Example: BAM SPP1 detection near vessels in GSE335898 for localisation, or tau-model BAM changes in GSE330686.

### G6 Causal anchor (at least one, pre-specified)
- **(a) Genetics.** A gene in the pair or its programme lies in an AD GWAS locus from a pre-specified list (to be built from the primary GWAS papers and verified before use) **or** has a myeloid/microglial eQTL that colocalises with an AD GWAS signal (coloc PP4 ≥ 0.8).
- **(b) Published perturbation.** A genetic loss- or gain-of-function study shows the downstream effect in a BAM-relevant system (e.g. Spp1 deletion, De Schepper 2023).
- **(c) Our own CausalODE.** In Phase 6, using public Perturb-seq data only (decision D5).

### G7 Specificity
All three must hold:
1. **Cell-type label shuffle within donor** (1,000 permutations): the observed effect is beyond the 99th percentile of the null.
2. **BAM-specific.** Fit the same G4 test on microglia (Micro-PVM_2/3). The effect must be at least 2× larger in PVM, **or** the cell-type × covariate interaction p < 0.05. Otherwise the result is a myeloid-wide effect and is reported as such.
3. **Regional control.** The effect is weaker in V1C (late, low pathology) than in the pooled neocortex; this is reported, not a hard requirement. A non-AD neurodegeneration control is not available (noted as a limitation).

### G8 Imaging confirmation (needed for "confirmed")
- **Pre-registered multiplex panel**, at minimum: CD206 or CD163, LYVE1, P2RY12, a vessel marker (CD31/COL4), SPP1 (human-validated clone to be confirmed), the receptor in question, and Aβ/pTau stains. Panel details are fixed in Phase 7.
- **Pass:** a donor-level difference in the predicted direction in perivascular BAMs, with effect size and n set in advance by a power calculation from G4.

## 2. Multiple testing across everything we explore
1. **Registry first.** Every hypothesis is entered in `hypotheses/registry.csv` (ID, timestamp, author/agent, prediction, primary test) **before** its primary test runs. This applies to hypotheses from parallel agents too. Unregistered results do not count.
2. **Screens generate hypotheses; they are not evidence.** The CytoSignal all-pairs screen and the LIANA+ screen are used to *nominate* hypotheses. Their own p-values are not counted as gate passes.
3. **One global FDR.** The primary G4 p-values of all registered hypotheses are corrected together with Benjamini–Hochberg at **FDR 0.05**, recomputed each time a hypothesis is added. A hypothesis can lose its pass status as more are added.
4. **Hold-out spent once.** Each hypothesis is tested on the hold-out once. The set of hold-out tests is corrected again with BH at 0.05.
5. The number of hypotheses explored and dropped is reported alongside the results.

## 3. Controls and calibration before freezing (Phase 1 → 2)

**Positive controls.** Each one has to be checked against primary literature in Phase 2 before it is used.
- BAMs sit closer to vessels than microglia do. Already seen in the Phase 0 audit; this is a sanity check, not a discovery.
- CSF1/IL34 → CSF1R on BAMs and microglia (maintenance signal).
- PDGFB (endothelium) → PDGFRB (mural cells): a non-BAM vascular contact pair.
- MRC1/LYVE1+ BAMs adjacent to PDGFRB+ mural/fibroblast cells.

**Negative controls.**
- LR pairs with no plausible brain expression (genes expressed in < 0.1% of cells), used as a calibration set.
- Spatially scrambled sections (coordinates permuted).
- Shuffled cell-type labels.

**False-positive rate, measured on our data.**
1. **Null splits.** Split the Not AD + Low ADNC discovery donors (about 16) into two random pseudo-groups, 200 times, and run G4. Target: FPR ≤ 0.05 at the frozen threshold.
2. **Spatial null.** Run CytoSignal on GSE335898 with the coordinates scrambled. Target: ≤ 5% of pairs significant after spatial FDR.

**False-negative rate (power), simulated.**
1. **scDesign3 simulation** on a GSE335898 section, with spiked-in LR increases (1.25×, 1.5× and 2× in BAMs within the chosen radius of endothelium). Target: power ≥ 0.8 at 2× and observed FDR ≤ 0.10.
2. **Donor-level power simulation** for G4: with 61 donors and the observed nuclei per unit, which effect sizes are detectable? Thresholds that we cannot reach are reported and not silently lowered.

**Tool installation check (required by the project rules).** Reproduce one published CytoSignal result with the authors' code, using their Visium HD data (GEO GSE291088, which is now reachable), before any BAM analysis.

## 4. Decisions for the researcher

| # | Decision | Proposed |
|---|---|---|
| P1 | Two-level verdict: "computationally supported" (G1–G7) vs "confirmed" (+G8 imaging) | Accept |
| P2 | snRNA-seq identity filter and the 50%-effect sensitivity rule (G1) | Accept |
| P3 | Choose the radius on healthy GSE335898 from {15–200 µm}; restricted permutation p < 0.01; ≥ 2 donors (G2) | Accept |
| P4 | Functional gate = NicheNet top 10% + LIANA+ rank ≤ 0.05 + overlap of CytoSignal-associated genes (G3) | Accept |
| P5 | Disease model: donor × region pseudobulk, ≥ 10 nuclei per unit, `dream` with donor random effect, joint Aβ/pTau; FDR < 0.05 and |log2FC/SD| ≥ 0.2 (G4) | Accept, or set a different minimum effect size |
| P6 | Hold-out replication: same direction, one-sided p < 0.05, ≥ 50% of the discovery effect (G5) | Accept |
| P7 | Causal anchor: at least one of GWAS/coloc, published perturbation, or CausalODE (G6) | Accept |
| P8 | Specificity: label-shuffle 99th percentile; ≥ 2× BAM vs microglia **or** interaction p < 0.05 (G7) | Accept |
| P9 | Global BH at 0.05 over all registered hypotheses, recomputed as hypotheses are added; screens don't count as evidence | Accept |
| P10 | **CAA in the hold-out split** (still pending): add "any CAA vs none" as a stratifier and re-run the split before any expression data is used | Accept |

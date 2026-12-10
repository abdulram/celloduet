# Checker v2 (FROZEN): G2 radius tuning and LR positive controls

*Status: **FROZEN v2, 2026-12-10 (decision D16)**, items V1–V6 approved as written; no tuning run existed when it was frozen. Implements decision D14 (2026-12-10: "use both datasets"). This is the single pre-data revision the frozen checker v1 allows (§3 → v2). It replaces only the G2 "Radius" bullet and the §3 LR positive-control bullets. Everything else in v1 is unchanged.*

## Why v1's rule cannot run (F15)

v1 says to pick the radius on GSE335898 from the §3 positive controls. That panel (300 genes) covers 6 of the 1,722 project LR interactions and none of the §3 controls (CSF1, IL34, CSF1R and PDGFB are absent).

## 1. What the radius is

In CytoSignal v0.5.1 (`inferEpsParams`, `R/analysis.r`), `r.eps.real` is a radius in µm. The Gaussian sigma is set so that 0.1% of the signal lies beyond it: sigma = r / √(−2 ln 0.001) ≈ r / 3.72. Only **diffusion-dependent** pairs use it. Contact pairs use Delaunay neighbours and do not depend on the radius.

Candidate radii stay as frozen in v1: **{15, 30, 50, 100, 200} µm**.

## 2. Data

| Role | Dataset | Sections | Unit |
|---|---|---|---|
| Choose the radius | GSE330686 wild-type, mouse, Xenium Prime 5K (WTM = GSM9730462, WTF = GSM9730464) | 2 (1 male, 1 female mouse) | section = animal |
| Check the chosen radius | GSE335898, healthy human Xenium | 15 sections, 8 donors | donor |

The tau-transgenic sections (TGM, TGF) are **not** used for tuning.

## 3. Positive controls (each checked in PubMed on 2026-12-10)

All are diffusion-dependent in project LR DB v1, so all respond to the radius.

| Pair | Expected receiver cells | Evidence (established) |
|---|---|---|
| CSF1 → CSF1R | microglia + BAMs | CSF1R is the CSF-1 receptor: Sherr et al. 1985, *Cell*, PMID 2408759, doi 10.1016/s0092-8674(85)80047-7. Adult microglia depend on CSF1R signalling: Elmore et al. 2014, *Neuron*, PMID 24742461, doi 10.1016/j.neuron.2014.02.040. |
| IL34 → CSF1R | microglia + BAMs | IL-34 is a CSF1R ligand: Lin et al. 2008, *Science*, PMID 18467591, doi 10.1126/science.1154370. |
| PDGFB → PDGFRB | mural cells | Endothelial PDGF-B recruits PDGFRβ+ pericytes: Lindahl et al. 1997, *Science*, PMID 9211853, doi 10.1126/science.277.5323.242; Hellström et al. 1999, *Development*, PMID 10375497, doi 10.1242/dev.126.14.3047. |
| VEGFC → KDR | endothelial cells | VEGF-C binds and activates KDR (VEGFR-2): Joukov et al. 1996, *EMBO J*, PMID 8617204 (no DOI in PubMed). |
| PDGFD → PDGFRB *(human check only; Pdgfd is not on the mouse panel)* | mural cells | PDGF-D is a PDGFRβ-specific ligand: Bergsten et al. 2001, *Nat Cell Biol*, PMID 11331881, doi 10.1038/35074588. |

**Limitations:**
- The PDGF-B evidence is from embryos. That the pathway is active in the adult brain is plausible, but I have not checked a primary source for it.
- The IL-34 and CSF-1 papers show binding and receptor identity, not which brain cells make the ligand.
- None of these is a BAM-specific signal. They validate the radius and the method, not any BAM hypothesis. The SPP1 axis has **no spatial positive control**: Spp1 is not on the mouse panel, and SPP1/CD44/integrins are not on the human one.

## 4. Cell-type calls (fixed before any run)

Mouse calls use the GSE330686 marker sets from the Phase 0 audit (`scripts/phase0/xenium_bam_check.py`), restricted to markers on the 5K panel. "Detected" means ≥ 1 count.

- **BAM:** ≥ 3 of {Mrc1, Cd163, F13a1, Lyve1, Siglec1, Ms4a7, Folr2} detected **and** 0 of {Tmem119, Cx3cr1, Sall1}. This is the Phase 0 audit rule.
- **Microglia:** ≥ 2 of {Tmem119, Cx3cr1, Sall1} and 0 BAM markers. This is the Phase 0 audit rule.
- **Endothelial:** ≥ 3 summed counts over {Pecam1, Flt1, Esam}. This is the Phase 0 audit rule (Cldn5 is absent from the panel).
- **Mural (new):** ≥ 2 of {Kcnj8, Vtn, Abcc9, Notch3, Cspg4, Des, Myh11} detected, and not endothelial. Pdgfrb is **deliberately excluded**: the receptor of the control pair must not define its own receiver cells.
- Receivers for CSF1R pairs (microglia + BAMs) are called from markers that do not include Csf1r.

## 5. CytoSignal runs

- **Software:** v0.5.1 (git b2c1a3c), project LR DB v1 (`resources/lr_db_v1/cytosignal_db.rds`).
- **Mouse genes:** mapped to the human-symbol DB through an explicit 1:1 ortholog table (F2). The source must be a downloaded, versioned table (MGI `HOM_MouseHumanSequence.rpt`). It will **not** be made by upper-casing mouse symbols. Genes without a 1:1 ortholog are dropped and counted.
- **Parameters** (as in the D1 reproduction, except the radius and scale):
  - scale.factor = 1 (Xenium coordinates are already in µm);
  - removeLowQuality counts.thresh = 50 (removes 0.9% of WTM cells);
  - 100,000 permutations;
  - inferSignif p.thresh 0.05, reads.thresh 50, sig.thresh 50;
  - seed 1.
- **Runs:** 2 sections × 5 radii × {real, scrambled} = **20 runs**.
  - The scrambled run permutes cell coordinates across cells within the section, with a fixed seed.
  - These go to ACCRE (D10).
- **Human check:** 15 sections at the chosen radius only. It is small (2 scorable control pairs) and may run here.

## 6. Selection rule

For each control pair *p*, section *s* and radius *r*:

1. Take CytoSignal's significant cells for *p* (spatial FDR < 0.05, as returned by `inferSignif`).
2. **Recovery** = log2 odds ratio of being significant in the expected receiver cells vs all other cells (Haldane +0.5 correction).
3. A pair-section with fewer than 50 significant cells (CytoSignal's own `sig.thresh`) scores **0** at that radius.

**R(r)** = median of recovery over the 4 mouse pairs × 2 sections (8 values).

**Negative-control constraint at each r:** in the scrambled run, at most **5%** of the interactions tested pass CytoSignal's significance filter. This uses v1's own 5% figure.

**Choice:**
- Among radii that meet the constraint in **both** sections, pick the one with the largest R(r).
- If two radii are within 0.25 log2 units of each other, take the **smaller** one (more local, closer to the 0–15 µm biology of G2).
- If no radius meets the constraint, the pipeline is wrong, not the threshold (Phase 2 rule). Stop and report.
- If R(r) ≤ 0 at every radius, the controls are not recovered. Stop and report. Do not pick a radius.

Results at the neighbouring radii are reported as sensitivity (unchanged from v1).

## 7. Human check (at the chosen radius)

- **Pairs:** PDGFD–PDGFRB and VEGFC–KDR on GSE335898.
- **Pre-stated expectation:** significant cells are enriched in the **0–15 µm** vessel band compared with the **> 50 µm** band.
- **Test:** compute the odds ratio per section, then take the median per donor.
- **Pass:** OR > 1 in **≥ 7 of 8 donors** for at least one of the two pairs (one-sided sign test p = 0.035).
- **If it fails:** the radius is **not** re-tuned (no second revision is allowed). Every later G2 result carries the flag "human radius check failed", and the researcher decides how to read G2.

Vessel bands, the vessel definition and the parenchymal-BAM restriction are the same as in the P-ID1 r2 control (`scripts/phase2/gse335898_bam_vessel_control.py`).

## 8. Decisions in this draft that are the researcher's

| # | Item | Proposed |
|---|---|---|
| V1 | Recovery metric: log2 OR of significant receiver cells, median over pairs × sections | Accept |
| V2 | Tie rule: within 0.25 log2 → smaller radius | Accept |
| V3 | Negative constraint: coordinate-scrambled sections, ≤ 5% of tested pairs significant. v1's "< 0.1% expressed" negative pairs are filtered by CytoSignal before testing, so they cannot measure false positives; they are reported but are not the constraint. | Accept |
| V4 | Mural-cell call without Pdgfrb | Accept |
| V5 | Human check: ≥ 7/8 donors OR > 1; failure flags G2 rather than re-tuning | Accept |
| V6 | Ortholog source: MGI HOM_MouseHumanSequence.rpt. It needs host `www.informatics.jax.org` allowed in this environment. | Accept |

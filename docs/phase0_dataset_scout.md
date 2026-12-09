# Dataset scout: public spatial transcriptomics for border-associated macrophages (BAMs) in AD (amyloid vs tau)

Date: 2026-12-09. Sources: PubMed/PMC full text through the PubMed MCP, GitHub, and the SEA-AD and Allen Brain Cell Atlas (ABC) S3 buckets.
**UNVERIFIED** marks anything I could not confirm from the primary paper or the repository. A fact with no tag was checked here.

## 0. Which hosts this container can reach (curl -m 15)

| Host | Reachable |
|---|---|
| sea-ad-single-cell-profiling.s3.amazonaws.com | YES (listed all 1,138,096 keys, about 3.84 TB) |
| allen-brain-cell-atlas.s3.us-west-2.amazonaws.com (ABC atlas) | **YES**. It holds the SEA-AD Xenium and multiregion files. |
| GitHub (git clone / ls-remote) | YES. `gh api search/*` is blocked (session-scoped), but cloning a known repo works. |
| GEO / NCBI (www, ftp, eutils), ENA, BioStudies, Zenodo, figshare (web + API), Synapse (web + repo API), CELLxGENE (api., datasets.), Single Cell Portal, 10x (www, cf.), brain-map.org portal, CNGB, NGDC, Mendeley Data, Dryad | NO (HTTP 000) |

The only datasets that are easy to mine from here are the Allen/SEA-AD S3 objects and anything posted on GitHub. Every mouse dataset below is on a host this container cannot reach.

---

## 1. Candidate datasets

The LR panel checked is Csf1r, Csf1, Il34, Cd74/MHC-II, Apoe, Trem2, C1q, C3, C3ar1, Pdgfb, Pdgfrb, Cxcl12, Cxcr4, Spp1, Cd44 and Tgfb1.
The BAM markers checked are Mrc1, Lyve1, Cd163, F13a1, Pf4, Ms4a7 and Siglec1.

### A. Zeng et al. 2023, Nat Neurosci 26:430: STARmap PLUS in TauPS2APP mice. Mixed amyloid and tau.
- PMID 36732642; DOI 10.1038/s41593-022-01251-x; PMC11332722.
- **Model and ages:** TauPS2APP (PS2 + APP + human tau triple transgenic) vs non-transgenic controls, at 8 and 13 months. All male.
- **Sample size:** 2 TauPS2APP and 2 controls at each age (8 mice in total). There is also a 64-gene validation set with 1 mouse per group. **This is below the ≥3 per group you need for donor-level statistics.**
- **Platform:** STARmap PLUS, an in-situ sequencing method with single-cell, subcellular resolution (voxel 95×95×350 nm). It covers cortex, hippocampus and corpus callosum fields of view, not the whole brain.
- **Panel:** 2,766 genes. I checked this against `python/2766-genes/genes.csv` in github.com/wanglab-broad/mAD-analysis.
  - **All BAM markers are present:** Mrc1, Lyve1, Cd163, F13a1, Pf4, Ms4a7, Siglec1, plus Lyz2, Ms4a6c, Dab2, Cbr2, Cd36, Folr2 and Ccr2.
  - **LR genes present:** Csf1r, Csf1, Cd74, H2-Aa, H2-Ab1, H2-Eb1, Apoe, Trem2, Tyrobp, C1qa/b/c, C3, C5ar1, Pdgfrb, Cxcl12, Cxcr4, Spp1, Cd44, Tgfb1, Tgfbr1, Tgfbr2, Igf1, Vegfa, Kdr, Flt1, Axl, Mertk, Pros1, Ccl2, Il1b, Tnf.
  - **LR genes absent:** Il34, C3ar1, Pdgfb, Lrp1, Ptprc, Gas6, Sirpa, Cd47, Tlr4.
- **Pathology in the same section:** yes. X-34 marks Aβ plaques and AT8 marks p-tau. Plaques are found in cortex and hippocampus; AT8 is strongest in CA1.
- **Cells:** 38,788 from TauPS2APP and 38,059 from controls. **The paper never mentions macrophages or PVMs**, so it reports no BAM count. BAMs would have to be re-clustered out of the microglia, and with about 77k cells the count will be small.
- **Unspliced reads:** no. This is targeted in-situ sequencing, so VeloCytoSignal is not possible.
- **Where the data are:** Single Cell Portal SCP1375 and Zenodo 10.5281/zenodo.7683099 (gene expression), with 10.5281/zenodo.7458952 also listed. These come from the repo README, not the paper text, which was not in the PMC XML. **Neither host is reachable from here.** The gene list and code are on GitHub, which is reachable.
- **Assessment:** best single-cell panel for BAMs with co-registered pathology, but n = 2 per group and amyloid and tau are mixed in one model. It cannot serve as either the pure amyloid arm or the pure tau arm.

### B. Tran et al. 2025, Mol Neurodegener: "APOE Christchurch enhances DAM response to plaque but suppresses response to tau". **Same lab, same platform, amyloid model and tau model.**
- PMID 39434878 (preprint PMID 38895362); DOI 10.1186/s13024-024-00793-x; PMC11752804.
- **Models and ages:**
  - 5xFAD (amyloid): 14 months, males.
  - PS19 (tau): 9 months, females plus 1 male ApoeCh.
  - Each model has four genotypes: WT, ApoeCh HO, model HEMI, and model;ApoeCh.
- **Sample size:** n = 3 mice per genotype, except n = 2 for PS19;ApoeCh. **That gives 3 WT and 3 transgenic animals per model.**
- **Platform:** NanoString/Bruker CosMx SMI, imaging-based with single-cell resolution. It used a "modified 1000-plex Mouse Neuro RNA panel" on fresh-frozen hemibrains (about 300 fields of view per slide over hippocampus and cortex), plus a 64/67-plex protein panel run on the same mice.
- **Cells:** 426,231, with a mean of 754 transcripts per cell.
- **Panel check:** I used Bruker's CosMx-Cell-Profiles `Mouse/Brain` matrix, which is labelled "CosMx Mouse Neuroscience Panel, excluding 50-plex Add-on" and has 950 genes.
  - **No canonical BAM markers:** Mrc1, Lyve1, Cd163, F13a1, Pf4, Ms4a7, Siglec1, Lyz2, Cd36 and Folr2 are all absent.
  - Its "Perivascular macrophages" profile is separated from microglia only by weak markers (Lilra5, Tlr4, Clec7a, Cd14).
  - **LR genes present:** Csf1r, Csf1, Cd74, H2-Aa, H2-Ab1, Apoe, Trem2, Tyrobp, C1qa/b/c, C3, C5ar1, Pdgfrb, Spp1, Cd44, Tgfb1, Tgfbr1, Ptprc, Axl, Mertk, Tlr4, Vegfa, Kdr, Flt1.
  - **LR genes absent:** Il34, C3ar1, Pdgfb, Cxcl12, Cxcr4, Tgfbr2.
  - The paper's "modified" add-on genes are **UNVERIFIED**.
- **Pathology:** Amylo-Glo, AT8 and MC1 staining was done on separate histology sections. Whether the CosMx sections carry a plaque or tau channel is **UNVERIFIED**; the protein panel's contents were not checked.
- **Unspliced reads:** no (imaging platform).
- **Where the data are:** no data-availability statement was in the PMC text. MODEL-AD data normally go to the AD Knowledge Portal (Synapse), but that is **UNVERIFIED** and Synapse is unreachable here anyway.
- **Assessment:** this is the only verified pair that matches platform, lab and regions across amyloid and tau with ≥3 animals per group plus WT. Two problems: **the panel cannot cleanly call BAMs**, and the ages, sexes and the WT arms are not shared between the two models.

### C. Xenium preprint: "High-Resolution Spatial Profiling of Microglia Reveals Proximity Associated Immunometabolic Reprogramming in AD" (bioRxiv 2025)
- PMID 40462993; DOI 10.1101/2025.05.16.654329; PMC12132303 (abstract only; PMC holds no full text).
- **Models:** PS19, APP/PS1 and 5xFAD, plus human dlPFC. All are Xenium with "a fully customized gene panel" over whole hemisections, with plaque-proximity analysis.
- **UNVERIFIED:** panel size and content, n, ages, accession, and the lab (none of these are in the abstract, and I did not record the authors). This could be the best "same-platform amyloid vs tau" design, but **you would need the full preprint and the data link to confirm it.**

### D. Miyoshi, Morabito et al. 2024, Nat Genet 56:2704: Visium on 5xFAD and human. Amyloid.
- PMID 39578645; DOI 10.1038/s41588-024-01961-x; PMC11631771.
- **Mouse arm:** 10x Visium (55 µm spots, whole transcriptome). Group sizes:

  | Age | WT | 5xFAD |
  |---|---|---|
  | 4 months | 10 | 10 |
  | 6 months | 10 | 10 |
  | 8 months | 10 | 10 |
  | 12 months | 8 | 12 |

  This is 212,249 spots, median 2,438 genes per spot.
- **Human arm:** Visium on prefrontal cortex: 10 controls, 9 early AD, 10 late AD, 10 DSAD. Plus snRNA-seq.
- **Strengths:** the whole transcriptome includes every BAM marker and LR gene. FASTQs should allow spliced/unspliced counting. It has by far the most replicates.
- **Weakness:** spot resolution, not single-cell. CytoSignal would run on mixed spots.
- **Accession and plaque co-registration:** **UNVERIFIED** (I did not confirm a GEO ID; GEO is unreachable from here).

### E. Johnston et al. 2025, Mol Psychiatry: MERFISH on 5xFAD × Trem2-R47H. Amyloid.
- PMID 39103533; DOI 10.1038/s41380-024-02651-0; PMC11746152.
- **Design:** 12 months; 19 coronal half-sections from 15 animals (WT, Trem2R47H, 5xFAD, 5xFAD;Trem2R47H). 432,794 cells.
- **Panel:** 300 genes (Vizgen VZG171; contents in Supp. Table 1, **not checked**). The text never mentions macrophages or PVMs.
- **Pathology:** plaques are segmented from DAPI and validated against ThioS/6E10 on a hold-out slide.
- **Accession:** **UNVERIFIED.**
- **Assessment:** good amyloid replicates, but the BAM-marker coverage is unknown and probably poor.

### F. Chen et al. 2020, Cell 182:976: ST + ISS in App NL-G-F. Amyloid.
- PMID 32702314; DOI 10.1016/j.cell.2020.06.038.
- **Platform:** spatial transcriptomics with 100 µm spots, whole transcriptome, plus targeted in-situ sequencing.
- **Assessment:** resolution is too coarse for per-cell CytoSignal.
- **UNVERIFIED:** n, ages and accession (no PMC full text). I recall GSE152506 from memory, which is **UNVERIFIED**.

### G. Mallach et al. 2024, Cell Rep: CosMx + Stereo-seq in the "amyloid plaque niche of an AD mouse model". Amyloid.
- PMID 38819990; DOI 10.1016/j.celrep.2024.114216.
- The abstract names neither the model, n, ages nor accession, so all of those are **UNVERIFIED** (no PMC text). Its CosMx arm probably shares the BAM-marker gap described under B, but that is inferred, not checked.
- If raw Stereo-seq data are available, the whole transcriptome would cover BAM markers and FASTQ-based velocity.

### H. Tau-only mouse spatial datasets found (all weak)
- **Sun et al. 2025 bioRxiv** (PMID 41332676, PMC12667751, DOI 10.1101/2025.11.19.689127)
  - rTg4510, CosMx 950 genes (same BAM-marker gap as B), 20 months, females.
  - **n = 2 rTg4510 and 2 WT.** AT8 is a segmentation channel, so tau is co-registered in the same section.
  - **Data are available only "from the lead contact upon reasonable request". Not public.**
- **Exp Mol Med 2026 PS19 study** (PMID 41688738, DOI 10.1038/s12276-026-01652-z)
  - GeoMx DSP whole-transcriptome atlas (WTA) on region-of-interest areas (not single-cell). PS19 at 2, 6 and 8–9 months; WT at 2 and 8 months; males.
  - ENA **PRJEB102065** (stated in the paper).
  - ROI-level data cannot support per-cell CytoSignal.
- **Yan et al. 2026 J Transl Med** (PMID 42351167): meninges–hippocampus communication in 5xFAD and PS19 by integrating bulk RNA-seq, proteomics and spatial transcriptomics. **Note its meningeal focus.** It appears to reanalyse independent spatial datasets; platform and accessions are **UNVERIFIED**.
- **I found no published PS19, rTg4510 or P301S dataset that is public, single-cell resolution, has a broad panel with BAM markers, and has ≥3 per group plus controls.** Candidates C and B are the closest.

### I. Human anchor: SEA-AD (Allen Institute / UW). **Reachable and easy to mine from this container.**

**I1. Gabitto et al. 2024 Nat Neurosci 27:2366, MTG** (PMID 39402379; DOI 10.1038/s41593-024-01774-5; PMC11614693)
- 84 donors. Includes MERFISH: **140-gene panel, 69 sections, 27 donors**.
- The MERFISH data are **not in either S3 bucket**. I grepped all 1.14M SEA-AD keys and the ABC prefixes for merfish/xenium/spatial and found 0 hits. The paper points to portal.brain-map.org, which is unreachable here. Whether the 140 genes include BAM markers is **UNVERIFIED**; it is a neuron-oriented panel and is unlikely to.

**I2. SEA-AD Multiregion snRNA-seq release (2026-06-22)**
- 10 regions (HIP, MEC, LEC, ITG, MTG, STG, FI, DFC/PFC, AnG, V1C); 84 donors in the donor table.
- **Pathology spread** (from ABC `metadata/SEA-AD-Multiregion-10X/20260801/disease.csv`):

  | Measure | Distribution |
  |---|---|
  | ADNC | High 42, Intermediate 21, Low 12, Not AD 9 |
  | Thal | 0–5 |
  | Braak | 0–VI |
  | Overall CAA Score | Not identified 33, Mild 13, Moderate 36, Severe 2 |

  Also includes APOE genotype, PMI, LATE and Lewy body staging.
- **The PVM supertype is "Micro-PVM_1".** I checked this with the GPBoost intercepts in `Multiregion_2026/model_outputs/gpboost_differential_expression_modeling/CPS_Local_ABeta/Micro-PVM_*`:

  | Gene | Micro-PVM_1 | Other Micro-PVM supertypes |
  |---|---|---|
  | MRC1 | −6.5 | −9.3 to −11.0 |
  | CD163 | −6.4 | −8.0 to −9.8 |
  | LYVE1 | −7.7 | −10.2 to −11.7 |
  | F13A1 | −5.0 | −8.8 to −9.9 |
  | SIGLEC1 | −7.9 | −11 to −13 |
  | MS4A7 | −7.9 | −8.4 to −9.4 |
  | P2RY12 | −9.9 | −7.5 to −7.8 |
  | CX3CR1 | −11.3 | −8.0 to −9.5 |
  | TMEM119 | −12.8 | −10.2 to −14.3 |

  PF4 was not tested. Micro-PVM_1 is high for every BAM marker and low for the microglial genes. Other immune supertypes are Monocyte and Lymphocyte.
- **Ready-made amyloid vs tau model outputs exist.** There are per-supertype DE folders `CPS_Local_ABeta/` and `CPS_Local_pTau/` (and `CPS_Local/`) for every supertype, including Micro-PVM_1.
  - At pooled p_adj < 0.05: 2,016 genes for local Aβ and 4,434 for local pTau.
  - The top hits are dominated by low-expression lncRNAs, so filter by expression before interpreting.
  - The per-donor, per-region CPS split into ABeta and pTau components is in `model_outputs/continuous_pseudo-progression_score/Global_and_Local_CPS.20260105.csv` (55 kB, 632 rows).
- **File formats:**
  - Region h5ads are large (for example MTG RNAseq final-nuclei is 33 GB; ABC `SEA-AD-Multiregion-10X/20260630/*-10X-raw.h5ad` files run 2–18 GB).
  - **The smallest useful object is `Multiregion_2026/previous_objects/SEA-AD_Microglia-and-Immune_multi-regional_final-nuclei_AAIC-pre-release.2025-07-24.h5ad` at 3.27 GB.** I did not download it (over the 50 MB cap).
  - Per-donor h5ads (0.2–0.5 GB each) exist under `*/RNAseq/previous_objects/donor_objects/`.
- **Unspliced reads:** h5ads hold UMI counts only. Raw FASTQ/BAM files are controlled-access (**UNVERIFIED** where; not in the S3 bucket).
- This is snRNA-seq, not spatial, so it is a reference for BAM states and pathology covariates rather than a CytoSignal substrate.

**I3. SEA-AD Caudate (CaH) Xenium: Kana et al. 2026, Cell Genomics, "Amyloid and tau display distinct patterns across Alzheimer's in anterior caudate"** (PMID 43020054; DOI 10.1016/j.xgen.2026.101427)
- **Location:** ABC bucket `expression_matrices/SEA-AD-CaH-Xenium/20261201/CaH-Xenium-raw.h5ad` (342 MB) and `-log2.h5ad` (396 MB), with metadata under `metadata/SEA-AD-CaH-Xenium/20261201/`. Reachable.
- **Design:** 10 donors and 35 sections, with Thal, Braak, CERAD, CAA and APOE recorded per donor:

  | ADNC | Donors | Thal / Braak / CAA |
  |---|---|---|
  | Not AD | 2 | — |
  | Low | 3 | — |
  | High | 5 | Thal 4–5, Braak V–VI; CAA Mild ×1, Moderate ×4 |

- **Panel:** 464 genes. LYVE1, CD38, APOE, TREM2, TYROBP, C1QA/B/C, CD44, ANGPT1, LPL and CCL4 are present. **MRC1, CD163, F13A1, MS4A7, SIGLEC1, CSF1R, CSF1, IL34, CD74, PDGFRB, CXCL12, CXCR4, SPP1 and TGFB1 are all absent**, which makes it weak for BAMs and LR analysis.
- **Annotation:** cells carry MapMyCells labels down to supertype, including Micro-PVM_1. Segmentation used a boundary stain (ATP1A1 + CD45 + E-cadherin).
- **Biological angle:** per the abstract, the caudate has mostly diffuse Aβ plaques in grey matter and p-tau threads in white matter, so grey matter is an amyloid-predominant, tau-poor environment.

---

## 2. Ranked recommendation

1. **Amyloid (mouse).** Primary choice: **Zeng 2023 STARmap PLUS (A)**. It is the best for CytoSignal on BAMs: single-cell resolution, a 2,766-gene panel that contains every BAM marker and most LR genes, and X-34 + AT8 in the same section. Caveats:
   - n = 2 per group per age.
   - TauPS2APP carries tau as well. Plaque-proximal analysis is effectively an amyloid niche, but the tau burden is not zero (AT8 is mostly CA1).
   - Data are on SCP/Zenodo, which this container cannot reach.

   If you need donor-level statistics with ≥3 per group, use **Miyoshi 2024 Visium 5xFAD (D)** instead: 8–12 per group, 4 ages, whole transcriptome, FASTQs usable for velocity. The cost is 55 µm spots, so you would need deconvolution or spot-level CytoSignal.
2. **Tau (mouse).** No ideal public dataset exists. In order of preference:
   - **(a) Tran 2025 PS19 CosMx (B):** n = 3 PS19 and 3 WT, single-cell. But the panel lacks Mrc1, Lyve1, Cd163, F13a1, Pf4 and Ms4a7, so BAMs must be called from weak markers, and the accession is UNVERIFIED.
   - **(b) The Xenium PS19 / APP/PS1 / 5xFAD preprint (C):** potentially the best matched pair if its custom panel contains BAM markers. Everything about it is UNVERIFIED; get the preprint's data statement first.
   - Do **not** use Sun 2025 rTg4510 (not public, n = 2) or the PS19 GeoMx study (ROI level).
3. **Comparability.** The only verified matched design is **Tran 2025 (5xFAD vs PS19, CosMx 1k, same lab, n = 3 + WT for each)**. Its ages differ (14 vs 9 months), its sexes differ (males vs females), and its panel is BAM-poor. If you pair Zeng (amyloid) with Tran PS19 (tau), platform, panel, ages and controls all differ, so restrict the comparison to within-dataset contrasts (transgenic vs WT effect sizes) and the LR genes both panels share. Following up C is the most promising way to get a truly matched pair.
4. **Human anchor.** **SEA-AD Multiregion snRNA-seq** (84 donors; Micro-PVM_1 = PVM, verified). Reasons:
   - It is reachable here.
   - It has Thal, Braak, CERAD, CAA, APOE and PMI for every donor.
   - It already contains supertype-level DE against *local Aβ* vs *local pTau* pseudoprogression, which is the human amyloid vs tau contrast you want.

   Add the **SEA-AD CaH Xenium** (10 donors, CAA-annotated, reachable, about 340 MB) as an amyloid-predominant spatial region, while remembering its BAM-marker-poor 464-gene panel. The MTG MERFISH (140 genes, 27 donors) is not reachable from here and is probably BAM-poor.
5. **Primary tauopathy contrast (tau without amyloid).** I did not find a public spatial PSP/CBD/FTLD-tau dataset with a broad panel; this needs a follow-up search. Sun 2025 mentions myelin changes in PSP tissue, but I did not verify a public spatial dataset from it.

## 3. VeloCytoSignal feasibility
Only sequencing-based spatial data with raw FASTQ can give spliced and unspliced counts. Of the candidates, that means Miyoshi Visium (D), Chen ST (F) and the Stereo-seq arm of Mallach (G), all of them amyloid. Every single-cell imaging dataset (STARmap, CosMx, MERFISH, Xenium) is out. **There is no verified tau dataset suitable for VeloCytoSignal.**

## 4. Local artefacts (scratchpad)
- `gh/mAD-analysis/python/2766-genes/genes.csv`: the STARmap 2,766-gene list.
- `cosmx_mouse_neuro_genes.txt`: 950 CosMx mouse neuro genes, from Bruker's profile matrix.
- `abc/cah_gene.csv`: the 464 CaH Xenium genes.
- `abc/cah_disease.csv`, `abc/mr_disease.csv`: donor pathology tables.
- `seade/cps.csv`: per-donor local Aβ / pTau CPS.
- `seade/Micro-PVM_1.csv`, `seade/pvm1_ptau.csv`: PVM DE vs local Aβ and local pTau.
- `sea/all.tsv`: the full SEA-AD key listing.

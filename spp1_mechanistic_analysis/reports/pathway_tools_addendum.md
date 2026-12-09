# Addendum: off-the-shelf pathway pipelines (2026-12-09)

## What was run, and with what
| Tool | Version | Source | Status |
|---|---|---|---|
| DESeq2 / edgeR / limma-voom | 1.42.0 / 4.0.16 / 3.58.1 | apt (Bioconductor) | run |
| limma camera / fry / roast | 3.58.1 | apt | run (the standard small-n competitive + self-contained tests) |
| GSVA | 1.50.0 | apt | run |
| gseapy preranked GSEA | 1.3.2 | PyPI | run |
| **PROGENy** | **1.24.0** | **apt** | **run — published mouse model, 14 pathways** |
| **decoupleR** | **2.8.0** | **apt** | **run — ulm, mlm, wmean, wsum, ora + consensus** |

## What could not be run, and why
| Tool | Reason |
|---|---|
| **fgsea** | Not packaged in apt. Source is on GitHub but building it compiles third-party code, which the session's permission policy blocked. gseapy prerank was used instead (same algorithm; fgsea's advantage is multilevel p-value precision, not a different answer). |
| **clusterProfiler / DOSE / enrichplot / ReactomePA** | Not in apt; Bioconductor and CRAN unreachable from this container. |
| **KEGG, Reactome, current MSigDB, Enrichr, g:Profiler, STRING** | Hosts blocked (re-probed 2026-12-09, all return no response). |
| **CollecTRI / DoRothEA TF regulons** | OmniPath blocked. So no proper TF-regulon activity; PROGENy covers *pathway* footprints only. |
| **goseq** | Installed, but no offline transcript-length table (biomaRt/TxDb unreachable), and length-bias correction is the entire point of goseq. |
| **SPIA / graphite** (topology-based) | Require KEGG/Reactome topologies — unreachable. |

## Result 1: PROGENy, with and without carry-over control (CD11b+)
Restricting to microglia-intrinsic genes is the key control, because several PROGENy footprints are rich in ECM/collagen genes that track the glial carry-over.

| Pathway | all genes p | **intrinsic genes p (BH)** | direction | verdict |
|---|---|---|---|---|
| TGFb | 2.2e-09 | 0.24 (0.33) | up | **collapses — carry-over** |
| Hypoxia | 3.8e-04 | 0.29 (0.33) | up | **collapses — carry-over** |
| NFkB | 2.9e-05 | 7.5e-04 (**0.011**) | up | survives (tracks the ex vivo IEG axis) |
| JAK-STAT | 0.020 | 4.7e-03 (**0.027**) | down | survives, strengthens |
| WNT | 0.023 | 5.7e-03 (**0.027**) | down | survives, strengthens |
| PI3K | 0.047 | 0.011 (**0.040**) | down | survives, strengthens |

PROGENy contains no sterol/cholesterol pathway, so it does not test the lipid claim either way.

**PI3K is a new finding and it contradicts my hand-curated set.** My frozen `H1_class_I_PI3K_AKT` module (component genes: Pik3ca/cb/cd/cg, Akt1-3…) gave NES +0.5, n.s. The published PROGENy footprint — downstream *responsive* genes rather than pathway components — gives PI3K activity **down** (BH 0.040). That is exactly the distinction the brief's §7.3 insists on, and the off-the-shelf model got it where my curation did not.

Caveat: PROGENy's own p-values are gene-level (they treat ~4,000 footprint genes as independent). The exact 3-vs-3 sample permutation on per-sample PROGENy scores bottoms out at p = 0.1 for every pathway.

## Result 2: decoupleR multi-method consensus on the frozen H1–H9 sets
| Gene set | ulm p (CD11b) | **consensus p (CD11b)** | ulm p (ACSA-2) | **consensus p (ACSA-2)** |
|---|---|---|---|---|
| SREBF2 targets | 9.9e-08 | **0.30** | 8.5e-09 (opposite sign) | 0.25 |
| Cholesterol biosynthesis | 9.0e-06 | **0.35** | 9.2e-10 (opposite sign) | 0.22 |
| DAM, Spp1 removed | 6.3e-07 | **0.31** | 8.6e-04 | 0.47 |
| Lysosomal proteases | 5.7e-06 | **0.38** | 0.16 | 0.76 |
| V-ATPase | 4.6e-05 | **0.36** | 6.7e-06 (opposite sign) | 0.35 |
| CONTROL interferon | 0.48 | 0.91 | 5.7e-04 | 0.46 |
| CONTROL inflammasome | 0.60 | 0.92 | 0.79 | 0.98 |

**decoupleR's consensus — the output its authors recommend — finds nothing significant in either fraction.** The single-method p-values are tiny, and are just as tiny *in the opposite direction* in the control fraction. That is the same inter-gene-correlation inflation camera already showed.

## Bottom line
Running the proper tools did not rescue the pathway claims; it sharpened them.
- The lipid/sterol and lysosomal set-level claims remain **unsupported** by every correlation-aware method (camera FDR 0.29–0.91; decoupleR consensus p 0.30–0.38).
- Two of the strongest raw footprint signals (TGF-β, hypoxia) are **carry-over artifacts**, which only became visible with the intrinsic-gene control.
- One new, defensible signal: **PI3K, JAK-STAT and WNT pathway activity lower, NF-κB higher**, from a published footprint model, surviving the carry-over control at BH < 0.05 — though still on gene-level p-values, with sample permutation at its n=3v3 floor.

---

# MMP investigation (2026-12-09)

Full table: `results/mmp_timp_full_table.tsv`. Figure: `figures/skeptic/mmp_investigation.png`.

## Most MMPs are not expressed in these microglia
Of 22 Mmp genes, **11 are flat zero** (Mmp1a, Mmp1b, Mmp3, Mmp7, Mmp10, Mmp13, Mmp20, Mmp21, Mmp27, and Mmp16/Mmp24 at <0.2 CPM). Only six MMP/TIMP genes clear 10 counts in all six libraries: Timp2 (1,011 CPM), Mmp14 (38), Timp3 (31), Mmp12 (24), Mmp2 (11).

| Gene | CD11b CPM | log2FC | p | padj | intrinsic | r carry-over | r neutrophil |
|---|---|---|---|---|---|---|---|
| Timp2 | 1011 | −0.10 | 0.18 | 1.00 | yes | −0.52 | 0.07 |
| Mmp14 | 38 | −0.02 | 0.90 | 1.00 | yes | 0.35 | 0.45 |
| Timp3 | 31 | +0.44 | 0.0008 | 0.091 | **no** | **0.92** | 0.67 |
| Mmp12 | 24 | +0.33 | 0.036 | 0.73 | yes | **0.87** | 0.83 |
| Mmp2 | 11 | +0.18 | 0.35 | 1.00 | yes | 0.39 | −0.12 |

Nothing reaches FDR. The two that move nominally (Timp3, Mmp12) both track the contamination axis.

## Mmp9 specifically: a neutrophil readout, not a microglial measurement
Raw counts per CD11b library: NTC 8, 21, 27 | Spp1 7, 18, **69**. Mean 2.6 CPM. In ACSA-2, 0–1 counts total.

The apparent +0.94 log2FC (p 0.33, padj 1.00) is carried entirely by mouse 6, the animal with the neutrophil excess (446 vs 23–81 CPM neutrophil panel).

| Correlation of Mmp9 with | r |
|---|---|
| neutrophil marker panel | **0.93** |
| S100a8 / S100a9 | 0.93 / 0.92 |
| Retnlg / Ngp / Camp | 0.94 / 0.88 / 0.91 |
| Lcn2 / Ltf | 0.92 / 0.94 |

MMP9 is a neutrophil secondary/tertiary-granule protein. Its signal here is contaminating granulocyte RNA.

**There was also no power to detect it.** Of 2,268 tested genes with baseMean between 0.5 and 20 — the band Mmp9 sits in — **zero** reached padj < 0.05. At this depth the experiment cannot resolve any fold change in Mmp9, in either direction.

## This retracts part of the earlier H7 claim
I previously reported the extracellular Aβ-degrading protease module as nominally higher (NES +1.68, p 0.007). Gene by gene:

| Gene | log2FC | status |
|---|---|---|
| Mmp9 | +0.94 | neutrophil contamination (r 0.93) |
| Ace | +0.35 | non-intrinsic, r carry-over 0.78 |
| Ece1 | +0.16 | non-intrinsic, r carry-over 0.76 |
| Mmp2, Ide, Mmp14, Prep | −0.02 to +0.18 | intrinsic, all flat |
| **Mme (neprilysin)** | — | **0.11 CPM, not testable** |

The module's positive score came from the three contamination-linked genes; every microglia-intrinsic member is flat, and neprilysin — the single most important Aβ-degrading peptidase — is not expressed at a measurable level in these cells. **The protease arm of H7 is withdrawn.**

## Implication for the SPP1 hypothesis
MMP cleavage of osteopontin (exposing the SVVYGLR integrin-binding site) is a real and mechanistically relevant process, and MMP9 degrades Aβ. But this dataset cannot speak to it: microglia are not the brain's main MMP9 source, MMP9 is regulated largely post-transcriptionally and secreted as an inactive zymogen, and the transcript here is a contamination proxy. If MMP activity matters to the model, measure it directly — gelatin zymography or an activity assay on tissue/CSF, plus full-length versus cleaved SPP1 by western — not by RNA.

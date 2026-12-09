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

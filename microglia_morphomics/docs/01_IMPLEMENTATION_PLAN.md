# Implementation plan: spatially resolved microglial morphomics (CAJAL + TMD/MorphOMICs)

This plan was written before any image data was available (see `00_DATA_AUDIT.md`). Every choice
that depends on the data is marked **[DATA]** and lives in `config/pipeline.yaml`. Nothing below
runs expensive computation until P0 has run on the real files and the outputs have been reviewed.

## Guiding rules

- **The unit of biological replication is the animal.** Cells are observations nested in sections
  nested in animals. No test treats cells as independent replicates.
- **Morphology is continuous.** There are no ramified, activated or amoeboid bins anywhere in the
  pipeline. Outputs are distances, embeddings and continuous descriptors.
- **Official code first.** Gromov–Wasserstein (GW) distances, sampling, SLB and qGW come from `cajal`.
  Barcodes and persistence images come from `tmd`. Bootstrapping comes from vendored MorphOMICs at a
  pinned commit. Anything custom lives in `morphomics_spp1/extensions/` and is labelled as an extension
  in code, logs and the methods text.
- **Two coordinate frames per cell.** The original tissue frame (µm, section-registered) is stored for
  spatial analysis. A soma-centred frame is used for morphology. GW is isometry-invariant by
  construction, so no alignment is needed for it.
- **Physical units throughout.** All geometry is in µm. No per-cell rescaling in the primary analysis.
  A scale-normalised GW variant is reported only as a secondary analysis, so that size and shape effects
  can be separated.
- **Blinding.** Treatment labels are joined only at the statistics stage. Segmentation and QC parameters
  are frozen on a treatment-blinded, animal-balanced tuning subset.
- **Reproducibility.** Configuration lives in YAML. Every RNG is seeded from the config. Each stage
  writes a provenance JSON (inputs, hashes, versions, parameters). Pipeline steps run under Snakemake.

## Planned layout

```
microglia_morphomics/
  config/pipeline.yaml            # all parameters; [DATA] items filled after P0
  config/samples.tsv              # file → animal, treatment, section, batch (user-supplied)
  morphomics_spp1/                # installable package
    io/  preprocess/  segment/  skeleton/  cajal_run/  tmd_run/  spatial/  stats/  qc/
    extensions/                   # every non-official method, clearly separated
  workflow/Snakefile
  scripts/00_audit_images.py
  tests/                          # synthetic fixtures + invariance tests
  vendor/MorphOMICs@<sha>/
  docs/
```

Large outputs (OME-Zarr, masks, distance matrices) go to a data directory outside Git.

---

## P0 · Image audit (metadata only, cheap)

`scripts/00_audit_images.py` uses BioIO (`bioio-czi`, `bioio-lif`, `bioio-ome-tiff` plugins), with
`tifffile` as fallback. For each file it records:

- format, scenes and positions, dims (T, C, Z, Y, X), dtype, physical pixel sizes in X, Y and Z
- channel names, fluorophores, excitation and emission wavelengths
- whether the mosaic is already stitched (single large plane vs a tile list with stage positions)
- objective and NA, plus a per-channel intensity histogram from a downsampled level

Channel identity is then confirmed visually against the expected pattern, which is written into a
`channels_confirmed.tsv` that the user signs off:

| Stain | Expected pattern |
|---|---|
| DAPI | nuclear, everywhere |
| IBA1 | ramified cells |
| 6E10 | extracellular plaques plus intraneuronal APP in 5xFAD |
| SPP1 | plaque-associated and cellular |

Outputs are `audit/image_inventory.tsv`, thumbnails, and an updated `00_DATA_AUDIT.md`.

## P1 · Conversion and preprocessing

- Convert each section once to **multiscale OME-Zarr** (chunked, e.g. 1×1024×1024 per channel; Z chunked if
  stacks are present). All later stages read lazily through Dask, so whole sections never load into RAM.
  The 15 GiB budget is enforced through chunk-wise `map_overlap`.
- Stitch only if P0 shows unstitched tiles **[DATA]**. The vendor-stitched mosaic is preferred. If
  stitching is needed, use stage positions plus phase-correlation refinement (`ashlar` or BigStitcher),
  followed by seam QC.
- Per-channel background correction: a rolling-ball or top-hat filter sized well above the process width
  (sizes in µm, not pixels). Also check flat-field and vignetting on tile-grid-aligned intensity profiles.
- Raw intensities are retained for SPP1 and 6E10 quantification. Correction is used only for
  segmentation, never for intensity measurements.
- Tissue mask from downsampled DAPI. Exclude folds, tears and bubbles via QC annotations.

## P2 · Anatomical context

- Preferred: register each sagittal section to the Allen CCFv3 with **ABBA** (QuickNII/VisuAlign as an
  alternative), driven by DAPI. Export the region label per pixel at a coarse level.
- Fallback: manual polygon ROIs (cortex, hippocampal subfields, subiculum, thalamus) drawn blind to
  treatment.
- Each cell gets a region label, its distance to the pial surface, and its tissue (x, y) in µm.

## P3 · Amyloid (6E10) and SPP1 quantification

- **Plaques:** threshold the 6E10 signal with an auto-threshold chosen on the tuning subset, then
  filter by size and shape (diameter ≥ ~5 µm **[DATA]**). This separates extracellular plaques from
  intraneuronal APP/Aβ immunoreactivity, which 6E10 also detects in 5xFAD. Plaques are kept as instance
  labels; compact-core and diffuse classes are optional and recorded as continuous descriptors.
- **Per-cell plaque context:** distance from the soma to the nearest plaque edge (from an EDT of the
  plaque mask), 6E10 area fraction in annuli of 10, 25 and 50 µm, and plaque count in the cell's territory.
- **Per-cell SPP1:** background-subtracted mean, integrated and fraction-positive SPP1 within the IBA1
  cell mask and soma, plus SPP1 in a peri-cellular shell to capture secreted or plaque-bound signal.
- **Per-animal knockdown check:** SPP1 signal in plaque-associated microglia, NTC vs SPP1-siRNA. This is
  a positive control that should be reported before any morphology claim.

## P4 · Single-microglia instance segmentation

Clustered, plaque-associated microglia are the hardest case and also the most relevant one. Silently
excluding them would bias the treatment effect, so they are flagged rather than dropped.

1. **Soma seeds:** IBA1-bright blobs (a LoG filter at soma scale) that overlap a DAPI nucleus. Cellpose
   on CPU can be benchmarked as an alternative on the tuning subset.
2. **Process foreground:** IBA1 after background correction, with a hysteresis threshold and a
   vesselness or ridge filter (Sato or Frangi) to keep thin processes.
3. **Territories:** marker-controlled watershed on the geodesic distance from each soma through the
   foreground. Pixels reachable from only one soma within a µm cut-off are assigned to it.
4. **QC flags per cell:**
   - touches a section, tile or tissue-damage edge, which means truncated
   - process fraction contested with neighbours
   - z-truncation estimate (if 3D), i.e. processes ending at the stack boundary
   - soma-only / no-process
   - IBA1 SNR
5. **Validation:** manual tracing of ~50–100 cells across animals (blind) to report the
   segmentation F1 score and skeleton-length agreement.

## P5 · Skeleton → rooted tree → SWC

- Skeletonise each cell mask (`skimage.morphology.skeletonize`, which handles 2D and 3D). Build the
  graph with `skan`, using physical spacing so that edge lengths are in µm.
- **Soma rooting:** collapse the soma mask to a single root node at its centroid. Skeleton branches
  entering the soma attach to the root as primary processes.
- **Tree validity:** 2D projection creates artificial loops where processes cross. These are broken by
  taking the **shortest-path tree from the soma** (Dijkstra on µm edge weights). The number of removed
  edges is logged per cell as a QC metric, and this step is an [extension].
- Prune spurs shorter than a µm threshold **[DATA, ~2× pixel size]**. Prune iteratively and report the
  sensitivity of results to this threshold.
- **SWC export:** node types are soma = 1 and processes = 3. Coordinates are in µm in a soma-centred
  frame. A sidecar table stores the original tissue (x, y[, z]) of the soma. Radius is taken from the
  mask EDT. Validity is checked with `cajal.swc.diagnostics` and by loading in `tmd.io.load_neuron`.

## P6 · Method A: CAJAL (primary)

**Representations, analysed separately:**

- **A1 Euclidean.** Points are sampled and pairwise Euclidean distances (µm) are computed.
- **A2 Geodesic.** Points are sampled on the rooted skeleton tree and intrinsic path-length
  distances (µm) are computed.

Both use the official functions `cajal.sample_swc.compute_icdm_all_euclidean` and
`cajal.sample_swc.compute_icdm_all_geodesic`. A combined (for example, averaged-normalised) distance is
considered only afterwards, as an [extension].

**Sampling strategy** (avoiding soma dominance):

- **S1 (primary).** Equidistant sampling along skeleton arc length, which is the official CAJAL SWC
  sampler. Soma mass is a single node, so processes dominate in proportion to their length.
- **S2 (comparison).** Boundary sampling of the 2D/3D mask with `cajal.sample_seg`. This captures
  thickness and soma shape but under-weights thin processes.
- Report how the sampled mass splits between the soma and processes for each strategy.

**Resolution benchmark,** on an animal-balanced subset of about 30 cells per animal after QC:

- n_points ∈ {25, 50, 100, 200, 400}.
- For each resolution, record wall time and peak memory per GW pair.
- Measure stability against the 400-point reference using Spearman correlation and a Mantel test of
  the distance matrices, plus kNN-retrieval overlap at k = 10.
- Seed variation: 5 seeds of sample-point placement.
- Choose the smallest n whose Mantel r ≥ 0.95 and kNN overlap is near its plateau.

**Invariance tests** (unit tests on synthetic cells):

- A rotated or translated copy of a cell gives GW ≈ 0.
- A ×1.5 scaled copy gives a non-zero GW, which proves µm scale is retained.
- Sample-point seeds make outputs bitwise reproducible.

**Scaling:**

1. Exhaustive GW on the subset with `cajal.run_gw.compute_gw_distance_matrix` (4 cores).
2. Project the cost to the full N from benchmarked per-pair time. This is O(N²): for example,
   5,000 cells gives about 12.5 M pairs.
3. If that is infeasible, use the official approximations:
   - `cajal.qgw.slb_parallel`, the lower bound, which is cheap and useful for kNN pre-filtering
   - `cajal.qgw.quantized_gw_parallel`, quantised GW
   Each is validated against exact GW on the subset.
4. [extension] Landmark embedding: GW from every cell to K medoid landmarks via
   `compute_gw_distance_matrix_query_target`, then landmark MDS. This is validated the same way.

**Outputs:**

- distance matrices for A1 and A2
- medoid and representative cells per animal and condition (`cajal.utilities.identify_medoid`)
- kNN retrieval galleries, with cell crops shown in tissue context
- UMAP/MDS embeddings
- Leiden clustering, used only as a descriptive neighbourhood structure and never as a morphotype label
- average shapes (`avg_shape`)

## P7 · Method B: TMD / MorphOMICs

**Per cell:**

1. Load the SWC with `tmd.io.load_neuron`.
2. Compute the radial-distance persistence barcode with `tmd.methods.get_ph_neuron` and
   `feature="radial_distances"`, the filtration MorphOMICs uses.
3. Convert to a persistence diagram.
4. Compute the persistence image with `tmd.Topology.analysis.persistence_image_data`:
   - **one global grid** with `xlim` and `ylim` from the pooled population
   - a fixed `bw_method` and a fixed `resolution` (e.g. 100×100)
   - an explicit, shared `norm_factor`. The default normalises each image by its own maximum, which
     would erase differences in magnitude between cells.
   - all values stored in the config
5. Vectorise the image to form the individual-cell topological feature vector.
6. Add scalar summaries: number of bars, total persistence, and maximum radial extent.

**Individual-cell embedding:** PCA, then UMAP on the persistence-image vectors, which is TMD-based. The
results and figures label this as a cell-level embedding.

**Population-level bootstrapping**, which is MorphOMICs' original approach, runs from the vendored code:

- Resample cells **within each animal**, average the persistence images, and repeat.
- This gives bootstrap pseudo-samples that inherit animal identity. They are then embedded with UMAP.
- The variation between animals is reported alongside the variation between conditions.
- Bootstraps are never pooled across animals in a way that hides n = animals.
- Figures and text keep bootstrapped population embeddings strictly separate from P7 cell-level embeddings.

**Documented deviations from MorphOMICs** (finalised after P0):

- If the data are 2D, radial distances are projected. The filtration is computed in the section plane,
  which underestimates true 3D radial extent, and crossing processes need the tree repair in P5.
- Truncation by section thickness shortens bars. QC therefore reports the bar-length distribution against
  the truncation flag.
- Skeletons come from our segmentation, not MorphOMICs' original pipeline.
- Rooting uses the soma centroid.
- Spur pruning follows P5.

## P8 · Spatial and statistical analysis

**Morphology axes:**

- CAJAL embedding coordinates
- TMD PCA coordinates
- the distance of each cell to the NTC reference medoid

**Spatial structure:**

- Map each axis in tissue coordinates.
- Measure spatial autocorrelation (Moran's I on a µm-radius graph) within each section.
- Relate morphology to plaque distance and local burden, SPP1 signal and region.

**Treatment effect, at the animal level:**

- Fit a linear mixed model: `axis ~ treatment * plaque_distance + region + (1|animal) + (1|animal:section)`
  using statsmodels MixedLM, or lme4 through R if available.
- **Distance-based test:** PERMANOVA on the GW and TMD distances, with treatment labels permuted at
  the **animal** level.
  - With 3 vs 3 animals there are only 20 distinct relabellings, so the minimum attainable p is 0.05.
  - This limit is stated up front. Effect sizes with animal-level CIs carry the inference.
- **Plaque-matched comparison:** compare treatments at matched plaque distance and burden, because
  SPP1 knockdown could change plaque load. Morphology effects are reported both conditional on and
  marginal over plaque context.
- **Method agreement:** Mantel test between the CAJAL and TMD distance matrices.
- **Multiple testing:** BH-FDR across regions and axes.
- **Sensitivity analyses:**
  - excluding flagged cells (truncated or contested)
  - varying the prune threshold
  - varying the sampling resolution

## P9 · Validation and tests

- **Synthetic fixtures:** procedurally generated trees with known branching and lengths, rendered to
  2D/3D images with noise and blur. The pipeline should recover the SWC with high total-length agreement,
  match the known barcodes, and order the GW distances as expected.
- **Unit tests:**
  - SWC validity
  - soma rooting
  - cycle breaking
  - µm-scale preservation
  - GW invariance
  - persistence-image grid consistency across batches
- CI runs these tests on fixtures only. No real data is committed.

---

## Execution order and checkpoints

1. **P0 on real data,** then a review of the audit with the user. ← *currently blocked here*
2. Tuning subset (blind, animal-balanced) through P1–P5, followed by segmentation validation (checkpoint).
3. P6 resolution benchmark and P7 parameter freeze (checkpoint: report cost and stability).
4. Full dataset through P1–P7, choosing exact GW or an approximation based on step 3.
5. P8 statistics, figures and the methods text.

## Open decisions for the user

1. The data location and sample sheet (see audit section 5).
2. The number of animals per arm and the sections per animal. This determines the minimum achievable
   p in animal-level permutation tests.
3. Whether to register to CCFv3 (ABBA) or use manual ROIs.
4. Which brain regions are the primary hypothesis-driven targets, e.g. subiculum or cortex layer 5,
   where 5xFAD plaques start, to keep multiple testing focused.

# Data audit: SPP1-siRNA 5xFAD microglial morphomics

**Audit date:** 2026-12-04
**Branch:** `claude/microglial-morphology-pipeline-u5heea`
**Status:** BLOCKED. No microscopy data is available to this environment.

## 1. Summary

| Question | Finding |
|---|---|
| Image format (CZI / LIF / OME-TIFF / TIFF / other) | **Unknown.** No image files exist in the repository, on any branch, or on the container filesystem. |
| Full z-stacks or 2D projections? | **Unknown.** This cannot be determined without the files. |
| Tiles stitched? | **Unknown.** |
| Pixel size, z-spacing, channel identities and order, dimensions | **Unknown.** Channel order will be read from file metadata (excitation/emission, fluor names) and confirmed against the staining pattern. It will not be inferred from filenames. |
| Animal / treatment / section / batch metadata | **None for imaging.** The bulk RNA-seq sample sheets on other branches (`55ZS67`, n=3 NTC + 3 SPP1 per sorted fraction, all male) describe a sequencing experiment. They are not linked to any histology section, so I did not assume these are the same animals. |
| Existing segmentation masks or annotations | **None found.** |
| Compute | 4 vCPU (Xeon, 2.3 GHz), 15 GiB RAM, no swap, **no GPU**, about 61 GB free disk, Python 3.12/3.13, `uv` available. |
| Official method implementations | **Both install and import cleanly** (verified, see section 4). |

## 2. What was searched

- Working tree of `claude/microglial-morphology-pipeline-u5heea` (= `main`): only `README.md` and `LICENSE`.
- Every remote branch (`main`, `claude/new-session-2e6idk`, `claude/rnaseq-data-analysis-krbtjk`,
  `claude/spp1-mechanistic-analysis`, `docs/claude-github-workflow`): bulk RNA-seq tables, scripts,
  figures and reports only. No imaging files, and no file mentions IBA1, 6E10, microscope or CZI
  except as gene or pathway names in DE tables.
- No `.gitattributes` or Git LFS pointers.
- Filesystem search (`/`) for `*.czi *.lif *.nd2 *.ims *.vsi *.ome.tif* *.zarr` and any `*.tif*` over 1 MB: nothing.
- `/mnt/user-data/{uploads,working,outputs}` and `/mnt/attach`: empty. No local computer folder is attached to this session.

## 3. Consequences

Section 3 of the brief says to audit before building, and the audit's answers decide most of the design:

- **2D vs 3D** decides whether CAJAL's geodesic representation runs on a 2D or a 3D skeleton. It also
  decides whether TMD radial barcodes come from projected geometry (a deviation from MorphOMICs, which
  used 3D confocal stacks) and how severe section truncation is.
- **Pixel and z size** set the sampling step in µm, the skeleton pruning thresholds and the persistence-image grid.
- **Format and stitching** decide the reader (BioIO plugin vs `tifffile`) and whether a stitching step is needed.
- **Animal identity** is the unit of replication for every statistical test and for MorphOMICs bootstrapping.
  Without it, no treatment comparison is valid.

I therefore have not written the image-processing pipeline against assumed inputs. The plan in
`01_IMPLEMENTATION_PLAN.md` is written so that every data-dependent choice is a config value,
fixed once the audit can be completed on real files.

## 4. Verified software environment

Installed into a fresh Python 3.12 virtual environment with `uv` and imported successfully:

```
cajal==2.0.3   tmd==2.4.3   pot==0.9.7.post1
numpy==2.5.5   scipy==1.18.1   scikit-image==0.26.0   skan==0.13.1
tifffile==2026.11.26   zarr==3.4.2   dask==2026.11.0   bioio==4.0.1
networkx==3.7   pandas==3.1.2
```

The official entry points confirmed present, which the plan relies on:

- **CAJAL**
  - `cajal.sample_swc`: `compute_icdm_all_euclidean`, `compute_icdm_all_geodesic`, `get_sample_pts_geodesic`
  - `cajal.run_gw`: `compute_gw_distance_matrix`, `compute_gw_distance_matrix_query_target`
  - `cajal.qgw`: `slb_parallel`, `quantized_gw_parallel`
  - `cajal.utilities`: `identify_medoid`, `avg_shape`, `knn_graph`, `leiden_clustering`
  - `cajal.swc`: `read_swc`, `batch_filter_and_preprocess`, `diagnostics`
- **TMD**
  - `tmd.Topology.methods`: `get_persistence_diagram`, `get_ph_neuron`, `get_ph_radii`
  - `tmd.Topology.analysis`: `persistence_image_data`, `get_average_persistence_image`

The MorphOMICs repository (`siegert-lab/MorphOMICs`) is not on PyPI. It will be vendored at a pinned
commit for its bootstrapping and UMAP workflow once network access to GitHub archives is confirmed.

## 5. What is needed to complete the audit

1. **The images.** Either push them, or a representative subset (one section per animal), to a
   location this session can read, or attach a local folder through Remote Control. Whole-slide scans
   should not go into Git. A shared bucket, an attached folder or an upload is preferable.
2. **A sample sheet**, one row per image: `file, animal_id, treatment (SPP1|NTC), section_id,
   sagittal_level (if known), imaging_batch/date, sex, age`.
3. **Acquisition details** that may not be in file metadata: microscope and objective (NA,
   magnification), confocal vs widefield, and whether any z-projection was applied before export.
4. Any existing masks, plaque annotations or atlas registrations (for example ABBA or QuickNII outputs).

Once (1) to (3) arrive, `scripts/00_audit_images.py` (plan step P0) will produce the per-file metadata
table (`audit/image_inventory.tsv`) that finalises this report.

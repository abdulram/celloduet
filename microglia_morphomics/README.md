# Microglial morphomics in SPP1-siRNA 5xFAD mice: local quick-start

Single-cell microglial morphology from tiled IBA1 / DAPI / SPP1 / 6E10 sections. It uses
**CAJAL** (Gromov–Wasserstein metric geometry) and **TMD / MorphOMICs** (topological
morphology descriptor), keeps each cell's tissue coordinates, and treats the animal as the unit of replication.

**Status:** planning only. No images have been analysed yet. Read these before you start:

- `docs/00_DATA_AUDIT.md`: what is known and unknown about the data and environment
- `docs/01_IMPLEMENTATION_PLAN.md`: the phased plan (P0–P9) the pipeline will follow

---

## 1. Requirements

| | |
|---|---|
| OS | **macOS on Apple Silicon (M1–M4)** or **Linux x86_64**. On **Windows, use WSL2 (Ubuntu)**. |
| Python | **3.12** (CAJAL 2.0.3 ships wheels for 3.9–3.12 only; 3.13 will not work) |
| RAM | 16 GB minimum, 32 GB+ recommended for whole sections |
| Disk | About 3× the size of the raw images (OME-Zarr copies, masks, distance matrices) |
| GPU | Not required |

> **Why WSL2 on Windows:** CAJAL publishes no Windows wheels. Intel Macs also have no wheel, so pip
> will try to compile it from source. If that fails, install Xcode Command Line Tools
> (`xcode-select --install`) or run under Linux.

## 2. Get the code

```bash
git clone https://github.com/abdulram/celloduet.git
cd celloduet
git checkout claude/microglial-morphology-pipeline-u5heea
cd microglia_morphomics
```

## 3. Create the environment

With **uv** (recommended; install from https://docs.astral.sh/uv/):

```bash
uv venv --python 3.12 .venv
source .venv/bin/activate
uv pip install -r requirements.txt
```

With **conda / mamba** instead:

```bash
conda create -n morphomics python=3.12 -y
conda activate morphomics
pip install -r requirements.txt
```

Install the reader for your microscope format. Only the one you need is required:

```bash
uv pip install bioio-czi       # Zeiss .czi
uv pip install bioio-lif       # Leica .lif
uv pip install bioio-ome-tiff  # OME-TIFF
uv pip install bioio-nd2       # Nikon .nd2
```

Check that the install worked:

```bash
python -c "import cajal, tmd, skan, tifffile, zarr, dask, bioio; print('environment OK')"
```

`requirements.txt` was verified on Linux x86_64 / Python 3.12 on 2026-12-04. It has not been
tested on macOS yet. Please report the output of the check above.

## 4. Put the images in place

**Keep images outside Git.** The `.gitignore` in this folder blocks the common microscopy formats,
but it is safest to keep data in a separate folder and point the pipeline at it.

Suggested layout (any location works):

```
~/microglia_data/
  raw/            # original .czi / .lif / .ome.tif files, untouched
  samples.tsv     # copy of config/samples_template.tsv, filled in
  work/           # pipeline outputs (created automatically)
```

Fill in **`samples.tsv`** from `config/samples_template.tsv`, with one row per image file:

| column | meaning |
|---|---|
| `file` | filename inside `raw/` |
| `animal_id` | unique mouse ID (**the unit of replication**) |
| `treatment` | `SPP1` or `NTC` |
| `section_id` | section identifier within the animal |
| `sagittal_level` | approximate mediolateral level, if known (else blank) |
| `imaging_batch` | session or date of acquisition |
| `sex`, `age_weeks` | animal covariates |
| `notes` | damage, folds, anything unusual |

Also note, for `docs/00_DATA_AUDIT.md`:

- microscope and objective (magnification and NA)
- confocal or widefield
- whether a z-stack or a maximum projection was exported
- whether tiles were stitched by the acquisition software

## 5. Start with Claude Code locally

Install Claude Code (https://code.claude.com), then from the repository root run:

```bash
cd celloduet
claude
```

Use a first message like this, replacing the path:

> Read `microglia_morphomics/README.md`, `docs/00_DATA_AUDIT.md` and `docs/01_IMPLEMENTATION_PLAN.md`.
> My images are in `~/microglia_data/raw/` and the sample sheet is `~/microglia_data/samples.tsv`.
> Run **step P0 only**: write `scripts/00_audit_images.py`, run it to read metadata (no full image
> loading), produce `audit/image_inventory.tsv` and thumbnails, and update the data audit.
> Do not guess channel order from filenames. Stop and show me the results before any segmentation
> or CAJAL/TMD computation.

Then paste the **complete original project brief**, including sections 4 onward. The first copy
was cut off at section 4 ("Use appropriate tools such as: … Sci").

Work in checkpoints, as in the plan:

1. **P0:** image audit. Review the channel identities and pixel sizes yourself.
2. **Tuning subset:** a few cells per animal, blind to treatment, run through segmentation and
   skeletonisation. Check the segmentation quality.
3. **Benchmark:** CAJAL sampling resolution, runtime and stability. Freeze the TMD parameters.
4. **Full dataset**, then statistics at the animal level.

## 6. What is in this folder

```
microglia_morphomics/
  README.md                       # this file
  requirements.txt                # pinned, install-verified dependencies
  config/samples_template.tsv     # sample-sheet template
  docs/00_DATA_AUDIT.md           # data/environment audit (to be completed at P0)
  docs/01_IMPLEMENTATION_PLAN.md  # full analysis plan
  .gitignore                      # keeps images and large outputs out of Git
```

## References

- Govek et al. (2023) CAJAL enables analysis and integration of single-cell morphological data using
  metric geometry. *Nat Commun*. https://doi.org/10.1038/s41467-023-39424-2. Docs: https://cajal.readthedocs.io/en/stable/
- Colombo et al. (2022) A tool for mapping microglial morphology, morphOMICs, reveals brain-region and
  sex-dependent phenotypes. *Nat Neurosci*. https://doi.org/10.1038/s41593-022-01167-6
- MorphOMICs: https://github.com/siegert-lab/MorphOMICs · TMD: https://github.com/BlueBrain/TMD

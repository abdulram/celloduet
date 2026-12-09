# Decisions log

- 2026-12-09 | Use GEO processed filtered matrices (no re-alignment) | GEO provides Cell Ranger filtered counts for all 25 libraries.
- 2026-12-09 | Donor IDs = paper ST1 IDs (NCI n / AD n) | GEO hippocampus titles share ST1 numbering; GEO cortex titles are renumbered, so they are linked by library code (e.g. O3_O3C ↔ 03_03_C). This reproduces the ST1 cortex subset exactly.
- 2026-12-09 | Batch = library-code prefix (01–05, H2004), **inferred** | The paper uses a batch covariate but doesn't publish it; 05 and H2004 are AD-only (partial confounding, to be revisited in Phase 2).
- 2026-12-09 | Python env = venv + pip (`env/requirements.txt`) | conda binary install was blocked in this session; R toolchain pending (see notes/00).

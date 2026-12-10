# G4 calibration pilot (2026-12-10)

Inputs: `/home/user/data/seaad_pvm_pb` built by `scripts/phase2/build_pvm_pseudobulk.py` (10 regions, 61 discovery donors; build log and G1 filter summary copied here). Hold-out donors were dropped at the metadata level before any expression was read.

| File | Script and arguments | What it is |
|---|---|---|
| nullsplit_0.csv, nullsplit_2.csv | `g4_calibration.R ... nullsplit 0 2` and `... nullsplit 2 10` | Frozen pipeline (dream + eBayes), 12 null splits of the 14 Not AD + Low donors (48 units) |
| kr_nullsplit_*.csv | same, 7th arg `Kenward-Roger` | Same 12 splits; results identical to Satterthwaite (see F20) |
| cpsperm_0.csv | `g4_calibration.R ... cpsperm 0 10` | Donor-permuted local CPS, all discovery units (50 donors), 10 permutations × 2 terms |
| diag_nullsplit.csv | `g4_nullsplit_diagnostics.R ... 0 12 ... 4` | Methods A–D on the same 12 splits |
| diag_D_200.csv | `g4_nullsplit_diagnostics.R ... 0 200 ... 1 D` | Donor-level limma (method D), 200 null splits |

## Results against the pre-stated targets

| Test | Target | Result | Verdict |
|---|---|---|---|
| Null splits, frozen pipeline (A) | ≤ 5% of splits with ≥ 1 gene passing | 5/12 (mean nominal rate 8.8%) | **FAIL** |
| Null splits, donor-level limma (D) | ≤ 5% of splits with ≥ 1 gene passing | 8/200 = 0.040 (95% CI 0.017–0.077); mean nominal 4.8% | PASS (pilot) |
| CPS permutation, frozen pipeline | per-gene nominal rate ≤ 0.06 | 0.047 over 20 tests (10 permutations); 0 tests with a gene passing | PASS (pilot; 1,000 permutations still to run) |

Methods on the same 12 splits: A dream+eBayes 8.8% nominal, 5 splits with passes; B dream without eBayes 7.1%, 4; C voom+duplicateCorrelation 9.1%, 7; D donor-level limma 6.5%, 1.

# Independent reruns of the results

The committed results were produced on macOS (Apple silicon) with GHC 9.4.8, Python 3.9.6, Qiskit 2.2.3, qiskit-qasm3-import 0.6.0, NumPy 2.0.2 and SciPy 1.13.1. They have been rerun twice on x86-64 Linux; this file records what was compared and every difference found. The two reruns' tie-dependent logs are kept here.

## Rerun of 2026-12-08: x86-64 Linux, the committed runs' versions

A fresh clone of this repository, built unchanged with GHC 9.4.8 (no build workaround), with Python 3.9.6, Qiskit 2.2.3, qiskit-qasm3-import 0.6.0, NumPy 2.0.2 and SciPy 1.13.1: the versions of the committed macOS runs, on a different processor and operating system. Every experiment the paper cites was rerun with the command recorded in its directory, and the outputs were compared with the committed ones.

### Identical

| Directory | Result |
|---|---|
| `examples`, `target`, `bounds` | Identical. |
| `levels` | Identical: (10,3) at n = 0, 1, 2, each reporting (2,0,1) with the same energy. |
| `search` | Step 1 (exhaustive), step 4 (128 queries) and step 5 (38 queries): identical; all reach (28,30,19). |
| `exhaustive` | Certificate identical: optimum (223,238,155), runner-up 5.0e-5 mHa (9.7e-7 scaled) above it, also at 50 digits. |
| `qaoa` | `summary.log` and all three grids identical. |
| `trotter` | Levels 0, 1 and 2: all 256 energies per level identical. Levels 3 and 4: rerun in progress. |
| `strang` | Compiler grid at level 0 identical; model grids equal up to the sign of zero. |
| `hamilton/01`–`05` | Identical, except that `table_zx_ord.tex` lists the tied orderings X→Z and Z→X (both 0.1933) in the opposite order. |

### Equal to floating-point roundoff

| Directory | Result |
|---|---|
| `precision` | Same (k, r) and valuation for all six targets; values within 2e-15. |
| `sweep` | All 50 rows within 2.5e-13 (relative). |
| `separation`, `direct`, `validation`, `scaling` | Same valuations, sweeps and queries; energies within 1e-12, fit residuals differ at the 1e-16 level. |
| `conditioning` | Within 1e-15. |
| `signs` | Within 2.6e-16. |
| `pair` | All 84 rows: same queries, atom applications, valuations, energies and regrets. Fit residuals differ at the 1e-16 level, and so do the condition numbers of fits that are singular to machine precision (about 1e17 to 1e18, `aware` methods at levels 3 and 4). |
| `regression` | All 22 checks pass; phase-aligned distances at most 1.164e-15 (1.123e-15 on macOS). |
| `calibration` | Same energies and optimum (q = 5, −√2); the committed log's header comes from an older version of the demo. |

### Differences caused by exact ties

Steps 2 and 3 reach (28,30,19) with 325 and 198 queries, as in the rerun of 2026-10-29, against 315 and 189 on macOS. With the same package versions, the count therefore depends on the machine: its beam keeps three of the four tied valuations at r = 3, and which three depends on rounding.

### Tests and proofs

`python3 -m unittest discover -s test -p 'test_*.py'`: 11 tests pass. `agda/VHamilton.agda` type-checks with Agda 2.6.3 and agda-stdlib 1.7.3; it has no postulates and no termination pragmas.

### Not rerun

`hamilton/06_chemistry_trotter_convergence` (Trotter levels up to 8, which the paper does not cite) was stopped for time.

## Rerun of 2026-10-29: x86-64 Linux, GHC 9.4.7, Qiskit 2.6.0

Every results folder was regenerated from a clean checkout of this branch, on a different machine (x86-64 Linux, GHC 9.4.7, Python 3, Qiskit 2.6.0), and compared with the committed outputs. The Haskell executables were built with `ghc` directly; the only change was replacing `Text.show i` with `Text.pack (show i)`, because this machine's `text` package is older than 2.1.2. `chem_vqe_sweep` was run with a no-op `matplotlib` stub, because it only plots.

### Identical, or equal to floating-point roundoff

| Folder | Result |
|---|---|
| `calibration` | One-qubit demo: same energies and optimum (q = 5, −√2). Only the printed header differs; it comes from an older version of the demo. |
| `target` | Target decomposition: identical JSON. |
| `levels` | (10,3) exhaustive at n = 0, 2: identical. |
| `precision` | Precision selection, 6 targets: same (k, r, q); values within 4e-15. |
| `separation`, `direct` | Step 5 at (10,5), (14,7), (14,10): same valuations, energies, sweeps and queries (29, 38, 53). Fit residuals differ at the 1e-16 level. |
| `sweep` | Exhaustive (k,r) sweep, 50 rows: within 2e-14. |
| `search` | Step 1 (exhaustive) and step 4 (fitted search from a coarse seed, 128 queries): identical. |
| `validation`, `scaling` | Validation (30 settings) and scaling (21 runs): within 6e-17. |
| `qaoa` | All three grids: identical. |
| `trotter` | Levels 0–3: all 256 energies identical per level. Level 4 was stopped at 158/256 by a time limit; all 80 logged energies match. An independent NumPy model of the Trotter circuit reproduces all five committed grids (levels 0–4) to 5e-13, the CSV rounding. |
| `pair` | `run.log` and all four CSVs: bit-identical. |

### Differences caused by exact ties

These come from valuations that prepare the same state. When φ1 = 0 or π/2, one branch of the first qubit is empty, so the clock behind it has no effect, and which tied valuation is reported depends on the last bits of the Qiskit energies.

- `levels_k10_r3_n1_rerun.log`: same energy (−0.2021484375), but the reported valuation is (2,2,1) instead of (2,0,1). All four values of α2 tie.
- `search_full_dyadic_beam_rerun.log` (step 2): same result, (28,30,19), but 325 queries instead of 315. A tie at r = 3 is broken differently, so the beam keeps different valuations.
- `search_coordinate_beam_rerun.log` (step 3): same result, but 198 queries instead of 189, from the same tie.

Since this rerun, exhaustive search counts energies within 1e-9 as tied and keeps the first in grid order, so it reports (2,0,1) on every machine. The beam searches of steps 2 and 3 have no such margin.

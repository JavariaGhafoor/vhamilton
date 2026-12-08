# Results

The paper's results are in directories named by the key the paper cites them with
(table 6 of the paper lists every key). The Hamilton reproductions are numbered in
run order; the run order of the VHamilton experiments is in
`docs/EXPERIMENT_RUN_ORDER.md`.

```text
results/
├── qaoa/          QAOA on one edge
├── trotter/       noncommuting block, Lie splitting
├── strang/        the same block, Strang splitting
├── signs/         the same block, clock signs
├── pair/          noncommuting pair and a free clock
├── hamilton/      reproductions of the Hamilton paper
│   ├── 01_zx_trotter_convergence/
│   ├── 02_zx_schedule_orderings/
│   ├── 03_zxy_schedule_orderings/
│   ├── 04_zz_commuting_exact/
│   ├── 05_chemistry_dyadic_error/
│   └── 06_chemistry_trotter_convergence/
└── chemistry/     chemistry benchmark of sections 7 and 8
    ├── examples/
    ├── calibration/
    ├── regression/
    ├── target/
    ├── levels/
    ├── precision/
    ├── separation/
    ├── sweep/
    ├── search/
    ├── conditioning/
    ├── direct/
    ├── validation/
    ├── scaling/
    ├── bounds/
    └── exhaustive/
```

`dyadic_vs_float/`, `trotter_search/`, `reproduction/` and `figures/` hold
supporting material that the paper does not cite directly.

The directories were renamed after the runs; raw logs keep the paths they were
run with (`results/hamilton_vqe/NN_...`, `results/trotter_vqe`, and so on).

Use the runners in `scripts/experiments/`. Each runner stores the exact command,
raw log, and structured/plot output needed by the corresponding result.
See `docs/EXPERIMENT_RUN_ORDER.md`.

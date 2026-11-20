# The noncommuting block with each choice of clock signs

Same block and target as `results/trotter_vqe` (`Z(α) ∥ X(β)` on |0⟩,
H = X + Y + Z, ground energy −√3 ≈ −1.7321).  Each clock is written forward
(+δ) or backward (−δ) in the program's syntax; a valuation only sets the
durations.  Energies are the program's exact meaning,
e^{-2πi(±aZ ± bX)} applied to |0⟩, not a compiled circuit.

| Program | best on the r = 4 grid | at ν | best on a 256 × 256 scan |
|---|---|---|---|
| both clocks forward (as in `results/trotter_vqe`) | −1.4142 | (0, 3) | −1.4142 |
| X clock backward | −1.7134 | (5, 12) | −1.7320 |
| Z clock backward | −1.7296 | (1, 3) | −1.7319 |
| both clocks backward | −1.4142 | (0, 5) | −1.4142 |
| sequential blocks [Z(a/2), X(b/2), Z(a/2), X(b/2)] | −1.7139 | (14, 3) | −1.7319 |

With both clocks forward the rotation axis lies between +X and +Z and no
orbit through |0⟩ reaches the ground state, so the program's best is −√2,
matching `results/trotter_vqe` at the same valuation (0, 3).  Running either
clock backward lets the exact single-rotation program reach the ground
energy.  The coarse Trotter circuits of `results/trotter_vqe` and
`results/trotter_vqe_strang` (−1.714 Lie level 1; −1.707 and −1.720 Strang
levels 0 and 1) come closer than the forward program, but not closer than the
program with one clock backward; the last row writes the level-1 circuit as
sequential blocks, an exact program of its own.

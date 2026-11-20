# VQE over a noncommuting block: Lie against Strang splitting

Same study as `results/trotter_vqe` (block `Z(α) ∥ X(β)` on |0⟩, target
H = X + Y + Z, grid r = 4, 256 valuations, levels n = 0…4), compiled with the
first-order Lie splitting and with the symmetric second-order Strang
splitting (`Compiler.compileSplitWith`, `Semantics.strangSchedule`).

At level n both splittings take 2^n steps of length h = 1/2^n.  A Strang step
is e^{Zh/2} e^{Xh} e^{Zh/2}; adjacent half-steps are merged, so a Strang
circuit runs one atom more than the Lie circuit (2^{n+1} + 1 against 2^{n+1}).

Commands: `COMMAND.txt`.

## How the numbers were obtained

Each diagonal gate is lowered to QASM by its own Python call, which makes a
full compiler run at levels 1–4 take hours.  The grids are therefore computed
by a matrix model of the compiled circuits, which is first checked against the
compiler (`validation.log`):

* Lie, levels 0–4: all 1,280 energies of `results/trotter_vqe` agree to
  5 × 10⁻¹³;
* Strang, level 0: the compiler's full grid (`compiler_grid_strang_r4_n0.csv`)
  agrees to 5 × 10⁻¹³;
* `test/test_splitting.py`: for this block, the compiled Lie and Strang
  circuits equal the model's products at levels 0–6 (Frobenius distance
  below 10⁻¹⁰ after global-phase alignment).

## Results (`comparison.csv`)

The program's own best energy on the grid is −√2 ≈ −1.414.

| n | compiled best, Lie | compiled best, Strang | mean \|E_n − E\|, Lie | mean \|E_n − E\|, Strang |
|---|---|---|---|---|
| 0 | −1.414 | **−1.707** | 1.044 | 1.110 |
| 1 | **−1.714** | **−1.720** | 0.635 | 0.566 |
| 2 | −1.414 | −1.414 | 0.530 | 0.311 |
| 3 | −1.414 | −1.414 | 0.235 | 0.085 |
| 4 | −1.414 | −1.414 | 0.103 | 0.020 |

Valuations whose compiled energy lies below −√2, anything the program
reaches: Lie 0, 6, 0, 0, 0 and Strang 12, 7, 0, 0, 0 for n = 0…4.

* From n = 2 on both splittings return the program's optimum (0,3) and
  (0,11), and the Strang landscape converges about four times per level
  against two for Lie.
* At n = 0 and 1 neither splitting represents the program: both reach below
  −√2, at valuations where the program's own energy is far higher (Strang
  n = 1: −1.720 at (15,13), where the program gives +1.054).  Second order
  improves convergence; it does not remove the change of landscape at coarse
  levels.

`results/trotter_pair` already contains a second-order schedule for the
chemistry pair (`sym` in `app/TrotterChemEnergies.hs`): its level n + 1 runs
the same unitary as Strang at level n.

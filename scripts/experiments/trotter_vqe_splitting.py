#!/usr/bin/env python3
"""Z(alpha) ∥ X(beta) on |0⟩, target X + Y + Z: Lie against Strang splitting.

Recomputes the Trotterized VQE study of results/trotter_vqe with both
splittings, using a matrix model of the compiled circuits, and checks the
model against the compiler before reporting anything:

  * Lie: every energy of results/trotter_vqe/trotter_grid_r4_n*.csv
    (the compiler's grids, levels 0-4);
  * Strang: the compiler's full level-0 grid in the output folder
    (compiler_grid_strang_r4_n0.csv).

test/test_splitting.py checks, for this block, that the compiled Lie and
Strang circuits equal the products used here at levels 0-6.

Usage:
    python3 scripts/experiments/trotter_vqe_splitting.py results/trotter_vqe results/trotter_vqe_strang
"""

import csv
import sys
from pathlib import Path

import numpy as np
from scipy.linalg import expm

X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1.0, -1.0]).astype(complex)
TARGET = X + Y + Z
R, LEVELS, TOL = 4, range(5), 1e-9


def evolve(H, t):
    return expm(-2j * np.pi * t * H)


def energy(U):
    psi = U[:, 0]
    return float(np.real(np.conj(psi) @ TARGET @ psi))


def circuit(a, b, n, splitting):
    """Z(a) runs first in each step, as in the compiler's schedule."""
    h, N = 1 / 2**n, 2**n
    if splitting == "lie":
        step = evolve(b * X, h) @ evolve(a * Z, h)
    else:
        half = evolve(a * Z, h / 2)
        step = half @ evolve(b * X, h) @ half
    return np.linalg.matrix_power(step, N)


def grid(n, splitting):
    q = range(2**R)
    return {(i, j): energy(circuit(i / 2**R, j / 2**R, n, splitting)) for i in q for j in q}


def read_grid(path):
    with open(path) as f:
        return {(int(r["q_alpha"]), int(r["q_beta"])): float(r["energy"]) for r in csv.DictReader(f)}


def write_grid(path, g):
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["q_alpha", "q_beta", "energy"])
        for (i, j), e in sorted(g.items()):
            w.writerow([i, j, f"{e:.12f}"])


def main(lie_dir, out_dir):
    lie_dir, out_dir = Path(lie_dir), Path(out_dir)
    exact = {(i, j): energy(evolve(i / 2**R * Z + j / 2**R * X, 1))
             for i in range(2**R) for j in range(2**R)}
    grids = {(s, n): grid(n, s) for s in ["lie", "strang"] for n in LEVELS}

    log = []
    for n in LEVELS:
        ref = read_grid(lie_dir / f"trotter_grid_r{R}_n{n}.csv")
        dev = max(abs(grids["lie", n][k] - ref[k]) for k in ref)
        log.append(f"lie n={n}: model vs compiler, {len(ref)} energies, max |diff| = {dev:.1e}")
        assert dev < TOL
    ref = read_grid(out_dir / f"compiler_grid_strang_r{R}_n0.csv")
    dev = max(abs(grids["strang", 0][k] - ref[k]) for k in ref)
    log.append(f"strang n=0: model vs compiler, {len(ref)} energies, max |diff| = {dev:.1e}")
    assert dev < TOL
    (out_dir / "validation.log").write_text("\n".join(log) + "\n")

    best_exact = min(exact.values())
    rows = []
    for s in ["lie", "strang"]:
        for n in LEVELS:
            g = grids[s, n]
            write_grid(out_dir / f"model_grid_{s}_r{R}_n{n}.csv", g)
            low = min(g.values())
            argmins = sorted(k for k, e in g.items() if e < low + 1e-9)
            rows.append({
                "splitting": s, "n": n,
                "compiled_min": f"{low:.6f}",
                "argmins": " ".join(f"({i},{j})" for i, j in argmins),
                "program_energy_at_argmins": " ".join(f"{exact[k]:.6f}" for k in argmins),
                "mean_abs_gap": f"{np.mean([abs(g[k] - exact[k]) for k in g]):.4f}",
                "max_abs_gap": f"{max(abs(g[k] - exact[k]) for k in g):.4f}",
                "below_program_min": sum(e < best_exact - 1e-9 for e in g.values()),
            })
    with open(out_dir / "comparison.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print("\n".join(log))
    print(f"program's own minimum on the grid: {best_exact:.6f}")
    for r in rows:
        print(r)


if __name__ == "__main__":
    main(*sys.argv[1:3])

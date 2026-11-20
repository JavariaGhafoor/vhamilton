#!/usr/bin/env python3
"""Z(alpha) ∥ X(beta) on |0⟩, target X + Y + Z: the program's own best energy for each choice of clock signs.

The program writes each clock forward (+delta) or backward (-delta) in its syntax; a
valuation only sets the durations, nu in {0, ..., 2^r - 1}.  For each of the four sign
choices this evaluates the exact program, e^{-2 pi i (s_a a Z + s_b b X)} with a, b the
clock values, at every valuation on the r = 4 grid (and on a fine continuous scan), and,
for comparison, the four half-turns of the level-1 Lie circuit written as sequential
blocks [Z(a/2), X(b/2), Z(a/2), X(b/2)], whose exact meaning is that circuit.

Usage:
    python3 scripts/experiments/clock_signs.py results/trotter_vqe_signs
"""

import json
import sys
from pathlib import Path

import numpy as np
from scipy.linalg import expm

X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1.0, -1.0]).astype(complex)
TARGET = X + Y + Z
R, FINE = 4, 256


def evolve(H, t=1.0):
    return expm(-2j * np.pi * t * H)


def energy(U):
    psi = U[:, 0]
    return float(np.real(np.conj(psi) @ TARGET @ psi))


def best(f, n):
    vals = {(i, j): f(i / n, j / n) for i in range(n) for j in range(n)}
    nu = min(vals, key=vals.get)
    return vals[nu], nu


def main(out_dir):
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    for name, sa, sb in [("both clocks forward (as in the paper)", 1, 1),
                         ("X clock backward", 1, -1),
                         ("Z clock backward", -1, 1),
                         ("both clocks backward", -1, -1)]:
        prog = lambda a, b, sa=sa, sb=sb: energy(evolve(sa * a * Z + sb * b * X))
        e, nu = best(prog, 2**R)
        e_fine, _ = best(prog, FINE)
        rows.append({"program": name, "best on the r = 4 grid": e, "at nu": list(nu),
                     f"best on a {FINE} x {FINE} scan": e_fine})
    zigzag = lambda a, b: energy(evolve(X, b / 2) @ evolve(Z, a / 2) @ evolve(X, b / 2) @ evolve(Z, a / 2))
    e, nu = best(zigzag, 2**R)
    rows.append({"program": "sequential blocks [Z(a/2), X(b/2), Z(a/2), X(b/2)]",
                 "best on the r = 4 grid": e, "at nu": list(nu),
                 f"best on a {FINE} x {FINE} scan": best(zigzag, FINE)[0]})
    report = {"target ground energy": -float(np.sqrt(3)), "rows": rows}
    (out_dir / "clock_signs.json").write_text(json.dumps(report, indent=2) + "\n")
    for r in rows:
        print(f"{r['program']:55s} grid {r['best on the r = 4 grid']:.4f} at {r['at nu']}   "
              f"scan {r[f'best on a {FINE} x {FINE} scan']:.4f}")
    print("ground", report["target ground energy"])


if __name__ == "__main__":
    main(sys.argv[1])

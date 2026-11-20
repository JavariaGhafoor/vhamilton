"""Check the compiler's Lie and Strang splittings against a matrix reference.

Builds and runs the Haskell driver app/SplittingCheck.hs, then compares each
compiled circuit with products of exact term exponentials.  Needs cabal and
Qiskit.  The driver takes several minutes (each two-qubit diagonal is lowered
by its own Python call); set SPLITTING_RECORDS to a file holding its output
to reuse it.  Run from the project root:
    python3 -m unittest discover -s test -p 'test_splitting.py' -v
"""

import json
import os
import subprocess
import unittest

import numpy as np
from scipy.linalg import expm

from scripts.semantics.denot import align_phase, hamiltonian

CABAL_FLAGS = os.environ.get("CABAL_FLAGS", "").split()


def load_records():
    saved = os.environ.get("SPLITTING_RECORDS")
    if saved:
        with open(saved) as f:
            return [json.loads(line) for line in f if line.strip()]
    subprocess.run(["cabal", "build", "-v0", *CABAL_FLAGS, "exe:splitting-check"], check=True)
    exe = subprocess.run(["cabal", "list-bin", "-v0", *CABAL_FLAGS, "splitting-check"],
                         check=True, capture_output=True, text=True).stdout.strip()
    out = subprocess.run([exe], check=True, capture_output=True, text=True).stdout
    return [json.loads(line) for line in out.splitlines() if line.strip()]


def circuit_unitary(qasm):
    from qiskit.qasm3 import loads
    from qiskit.quantum_info import Operator
    return Operator(loads(qasm)).data


def evolve(H, t):
    return expm(-2j * np.pi * t * H)


def lie_reference(Hs, n):
    h = 1 / 2**n
    step = np.eye(Hs[0].shape[0], dtype=complex)
    for H in Hs:  # the first term runs first, so it is the rightmost factor
        step = evolve(H, h) @ step
    return np.linalg.matrix_power(step, 2**n)


def strang_reference(Hs, n):
    h = 1 / 2**n
    step = evolve(Hs[-1], h)
    for H in reversed(Hs[:-1]):
        step = evolve(H, h / 2) @ step @ evolve(H, h / 2)
    return np.linalg.matrix_power(step, 2**n)


def distance(Uc, Uref):
    return np.linalg.norm(align_phase(Uc, Uref) - Uref)


class SplittingTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.records = load_records()
        cls.by_key = {(r["name"], r["n"], r["splitting"]): r for r in cls.records}

    def terms(self, r):
        return [hamiltonian(t, r["valuation"]) for t in r["terms"]]

    def exact(self, r):
        return evolve(hamiltonian(r["proc"], r["valuation"]), 1)

    def test_circuits_match_reference_products(self):
        for r in self.records:
            with self.subTest(name=r["name"], n=r["n"], splitting=r["splitting"]):
                ref = (lie_reference if r["splitting"] == "Lie" else strang_reference)(
                    self.terms(r), r["n"])
                self.assertLess(distance(circuit_unitary(r["qasm"]), ref), 1e-10)

    def test_commuting_terms_are_exact(self):
        for r in self.records:
            if r["name"] == "commuting":
                with self.subTest(n=r["n"], splitting=r["splitting"]):
                    self.assertLess(distance(circuit_unitary(r["qasm"]), self.exact(r)), 1e-10)

    def test_strang_is_lie_with_a_half_step_moved_to_the_ends(self):
        # S2(h)^N = e^{-A h/2} (Lie of B ∥ A)^N e^{A h/2}, with A the first term.
        for n in range(7):
            with self.subTest(n=n):
                strang = self.by_key[("zx", n, "Strang")]
                lie_swapped = self.by_key[("xz", n, "Lie")]
                A = self.terms(strang)[0]
                h = 1 / 2**n
                expected = evolve(A, -h / 2) @ circuit_unitary(lie_swapped["qasm"]) @ evolve(A, h / 2)
                self.assertLess(distance(circuit_unitary(strang["qasm"]), expected), 1e-10)

    def test_convergence_order(self):
        # Halving the step divides the error by about 2 (Lie) and 4 (Strang).
        for name in ["zx"]:
            for splitting, factor in [("Lie", 2), ("Strang", 4)]:
                errs = [distance(circuit_unitary(self.by_key[(name, n, splitting)]["qasm"]),
                                 self.exact(self.by_key[(name, n, splitting)]))
                        for n in range(3, 7)]
                ratios = [a / b for a, b in zip(errs, errs[1:])]
                with self.subTest(name=name, splitting=splitting, ratios=ratios):
                    for q in ratios:
                        self.assertGreater(q, 0.8 * factor)
                        self.assertLess(q, 1.25 * factor)

    def test_atom_counts(self):
        # Lie runs N m atoms; Strang merges adjacent copies and runs N (2m - 2) + 1.
        for r in self.records:
            m, N = len(r["terms"]), 2**r["n"]
            expected = N * m if r["splitting"] == "Lie" else N * (2 * m - 2) + 1
            with self.subTest(name=r["name"], n=r["n"], splitting=r["splitting"]):
                self.assertEqual(r["atoms"], expected)


if __name__ == "__main__":
    unittest.main()

"""UCCSD statevector energies and densities against independent PySCF FCI."""

import importlib
import unittest
from importlib.util import find_spec

import numpy as np


@unittest.skipUnless(
    all(find_spec(name) for name in ("pyscf", "qiskit_nature", "qiskit_algorithms")),
    "optional VQE dependencies",
)
class TestVQE(unittest.TestCase):
    def setUp(self):
        self.vqe = importlib.import_module("client-vqe")
        self.fci = importlib.import_module("client-fci")
        self.h = np.array([[-0.2, -0.4], [-0.4, 0.15]])
        self.g = np.zeros((2,) * 4)
        self.g[0, 0, 0, 0] = 1.0
        self.g[1, 1, 1, 1] = 0.7

    def compare(self, state, reference):
        self.assertAlmostEqual(state.energy, reference.energy, places=9)
        np.testing.assert_allclose(state.rdm1, reference.rdm1, atol=1e-6)
        np.testing.assert_allclose(state.rdm2, reference.rdm2, atol=1e-6)
        self.assertLess(state.residual, 1e-6)

    def test_embedding(self):
        fci = self.fci.prepare(self.g, (1, 1), self.fci.parse_args([]))
        args = self.vqe.parse_args(["--two-qubit-reduce", "--reps", "2"])
        solve = self.vqe.prepare(self.g, (1, 1), args)
        first, a = solve(self.h)
        self.compare(first, fci(self.h)[0])
        h = self.h + np.diag([0.06, -0.01])
        second, b = solve(h)
        self.compare(second, fci(h)[0])
        np.testing.assert_array_equal(b["initial_point"], a["parameters"])
        self.assertGreater(np.linalg.norm(a["parameters"]), 0.1)

    def test_spin_blocks(self):
        # Distinguish ab from ba and exercise untapered parity indexing.
        ab = self.g.copy()
        ab[0, 0, 1, 1] = 0.4
        ab[1, 1, 0, 0] = 0.22
        g = np.array([self.g, ab, self.g * 0.8])
        h = np.array([self.h, [[-1.0, -0.15], [-0.15, 0.7]]])
        args = self.vqe.parse_args(["--uhf", "--reps", "2"])
        reference = self.fci.parse_args(["--uhf"])
        result, _ = self.vqe.prepare(g, (1, 1), args, np.eye(2))(h)
        self.compare(result, self.fci.prepare(g, (1, 1), reference, np.eye(2))(h)[0])

    def test_incomplete_ansatz(self):
        args = self.vqe.parse_args(["--residual-tol", "1e-5"])
        with self.assertRaisesRegex(ValueError, "residual"):
            self.vqe.prepare(self.g, (1, 1), args)(self.h)

    def test_failed_optimizer(self):
        args = self.vqe.parse_args(["--maxiter", "1"])
        with self.assertRaisesRegex(RuntimeError, "optimization failed"):
            self.vqe.prepare(self.g, (1, 1), args)(self.h)

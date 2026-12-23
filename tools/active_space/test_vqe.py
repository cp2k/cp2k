"""Statevector VQE energies and densities against independent PySCF FCI."""

import importlib
import unittest
from importlib.util import find_spec
from io import BytesIO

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

    def pair_integrals(self):
        g = self.g.copy()
        for i in range(2):
            for j in range(2):
                g[i, 1 - i, j, 1 - j] = 0.17
        return g

    def test_pair_excitations(self):
        # With no hopping, the ground state mixes only the two closed shells.
        h = np.diag([-1.0, 0.2])
        g = self.pair_integrals()
        reference = self.fci.prepare(g, (1, 1), self.fci.parse_args([]))(h)[0]
        for name in ("puccd", "puccsd", "succd"):
            with self.subTest(ansatz=name):
                args = self.vqe.parse_args(["--ansatz", name])
                state, _ = self.vqe.prepare(g, (1, 1), args)(h)
                self.compare(state, reference)

    def test_adaptive_embedding(self):
        from qiskit import qpy

        # Turning on hopping requires new operators in the second solve.
        g = self.pair_integrals()
        fci = self.fci.prepare(g, (1, 1), self.fci.parse_args([]))
        args = self.vqe.parse_args(
            ["--adapt", "--two-qubit-reduce", "--output", "state.npz"]
        )
        solve = self.vqe.prepare(g, (1, 1), args)
        h = np.diag([-1.0, 0.2])
        first, a = solve(h)
        self.assertEqual(len(a["parameters"]), 1)
        self.compare(first, fci(h)[0])
        second, b = solve(self.h)
        self.compare(second, fci(self.h)[0])
        (circuit,) = qpy.load(BytesIO(b["circuit_qpy"].tobytes()))
        self.assertGreater(circuit.num_parameters, 1)
        self.assertEqual(circuit.num_parameters, len(b["parameters"]))
        self.assertEqual(len(b["initial_point"]), 0)

    def test_incomplete_adaptation(self):
        args = self.vqe.parse_args(["--adapt", "--adapt-maxiter", "1"])
        with self.assertRaisesRegex(RuntimeError, "ADAPT-VQE failed"):
            self.vqe.prepare(self.g, (1, 1), args)(self.h)

    def test_incomplete_ansatz(self):
        args = self.vqe.parse_args(["--residual-tol", "1e-5"])
        with self.assertRaisesRegex(ValueError, "residual"):
            self.vqe.prepare(self.g, (1, 1), args)(self.h)

    def test_failed_optimizer(self):
        args = self.vqe.parse_args(["--maxiter", "1"])
        with self.assertRaisesRegex(RuntimeError, "optimization failed"):
            self.vqe.prepare(self.g, (1, 1), args)(self.h)

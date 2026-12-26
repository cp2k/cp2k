"""PyBEST pair response densities in the CP2K active orbitals."""

import importlib
import unittest
from importlib.util import find_spec

import numpy as np


@unittest.skipUnless(find_spec("pybest"), "optional PyBEST solver")
class TestPyBEST(unittest.TestCase):
    def test_embedding_updates(self):
        # The two-site extended Hubbard singlet is exactly a single pair
        # in the bonding/antibonding basis. Rotate away from it for OO-pCCD.
        client = importlib.import_module("client-pybest")
        eri = np.zeros((2,) * 4)
        eri[0, 0, 0, 0] = eri[1, 1, 1, 1] = 1.2
        eri[0, 0, 1, 1] = eri[1, 1, 0, 0] = 0.2
        for method, angle in [("pccd", np.pi / 4), ("oo-pccd", 0.53)]:
            c, s = np.cos(angle), np.sin(angle)
            u = np.array([[c, -s], [s, c]])
            g = np.einsum("pqrs,pi,qj,rk,sl->ijkl", eri, u, u, u, u)
            args = client.parse_args(["--method", method])
            solve = client.prepare(g, (1, 1), args)
            for t in (0.5, 0.3):
                with self.subTest(method=method, hopping=t):
                    h = u.T @ np.array([[0.0, -t], [-t, 0.0]]) @ u
                    state, _ = solve(h)
                    gap = np.sqrt(1 + 16 * t**2)
                    self.assertAlmostEqual(state.energy, (1.4 - gap) / 2, places=10)
                    bond = 4 * t / gap
                    dm = u.T @ np.array([[1, bond], [bond, 1]]) @ u
                    np.testing.assert_allclose(state.rdm1, dm, atol=1e-8, rtol=0)

    def test_two_pair_response(self):
        # The inter-pair direct and exchange blocks vanish in a one-pair test.
        # Compare the response to a change in the two-body Hamiltonian.
        client = importlib.import_module("client-pybest")
        args = client.parse_args([])
        h = np.diag([-2.0, -1.0, 1.0, 2.0])
        rng = np.random.default_rng(42)
        factors = rng.normal(size=(2, 4, 4)) * 0.1
        factors += factors.transpose(0, 2, 1)
        g, delta = np.einsum("ipq,irs->ipqrs", factors, factors)

        def solve(x):
            return client.prepare(g + x * delta, (2, 2), args)(h)[0]

        eps = 1e-5
        slope = (solve(eps).energy - solve(-eps).energy) / (2 * eps)
        gamma = solve(0.0).rdm2
        np.testing.assert_allclose(gamma, gamma.transpose(1, 0, 3, 2))
        self.assertAlmostEqual(0.5 * np.sum(gamma * delta), slope, places=8)

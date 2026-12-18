"""FCI state averaging and spin-channel conventions."""

import importlib
import unittest
from importlib.util import find_spec

import numpy as np


@unittest.skipUnless(find_spec("pyscf"), "optional PySCF reference client")
class TestFCI(unittest.TestCase):
    def setUp(self):
        self.fci = importlib.import_module("client-fci")

    def test_equal_weights(self):
        # The lowest two singlets have occupations (2,0) and (1,1).
        h = np.diag([-1.0, 0.0])
        g = np.zeros((2,) * 4)
        args = self.fci.parse_args(["--nroots", "2", "--state-avg"])
        s, extra = self.fci.prepare(g, (1, 1), args)(h)
        np.testing.assert_allclose(extra["root_energies"], [-2.0, -1.0])
        np.testing.assert_allclose(s.rdm1, np.diag([1.5, 0.5]), atol=1.0e-10)
        np.testing.assert_allclose(np.einsum("pqrr->pq", s.rdm2), s.rdm1, atol=1.0e-10)
        self.assertAlmostEqual(s.energy, -1.5)

    def test_separate_orbitals(self):
        # The two occupied orbitals have the same index, but zero overlap.
        h = np.array([np.diag([-1.0, 0.0]), np.diag([-2.0, 0.0])])
        g = np.zeros((3, 2, 2, 2, 2))
        args = self.fci.parse_args(["--uhf"])
        s, _ = self.fci.prepare(g, (1, 1), args, np.array([[0.0, 1.0], [1.0, 0.0]]))(h)
        self.assertAlmostEqual(s.energy, -3.0)
        self.assertAlmostEqual(s.spin_square, 1.0)
        np.testing.assert_allclose(s.rdm1s, [np.diag([1.0, 0.0])] * 2, atol=1.0e-10)

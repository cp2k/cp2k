"""Run with python -m unittest discover -s tools/active_space."""

import importlib
import unittest
from importlib.util import find_spec

import numpy as np

if not find_spec("qiskit_sqd"):
    raise unittest.SkipTest("optional Qiskit SQD dependencies")

from pyscf import fci
from qiskit.primitives import BitArray

sqd = importlib.import_module("client-sqd")


class TestSQD(unittest.TestCase):
    def setUp(self):
        self.h1 = np.array([[-1.0, 0.2, 0.1], [0.2, 0.1, -0.2], [0.1, -0.2, 0.3]])
        self.eri = np.zeros((3,) * 4)
        for i in range(3):
            self.eri[i, i, i, i] = 0.5
        self.args = sqd.parse_args([])

    def test_selected_space(self):
        # Occupations of orbital 2 are missing. The product has 2 x 2 strings.
        bits = BitArray.from_counts({"001001": 7, "010001": 18}, num_bits=6)
        result = sqd.solve(self.h1, self.eri, (1, 1), bits, self.args)
        self.assertEqual(result.size, 4)
        self.assertEqual(result.rdm1[2, 2], 0.0)
        exact, _ = fci.direct_spin0.kernel(self.h1, self.eri, 3, 2)
        self.assertGreater(result.energy, exact + 1e-3)
        bad = BitArray.from_counts({"000011": 20}, num_bits=6)
        with self.assertRaisesRegex(ValueError, "electron counts"):
            sqd.solve(self.h1, self.eri, (1, 1), bad, self.args)

    def test_complete_groups(self):
        # Neither the reference nor the spin partner of 010001 was sampled.
        # Pooling the two orientations of 100001 puts its group first.
        bits = BitArray.from_counts(
            {"100001": 4, "001100": 4, "010001": 7, "111000": 12}, num_bits=6
        )
        self.assertEqual(
            list(sqd.determinants(bits, 3, 1, 4)), [(1, 1), (1, 4), (4, 1)]
        )
        self.assertEqual(list(sqd.determinants(bits, 3, 1, 2)), [(1, 1)])
        args = sqd.parse_args(["--spin-complete", "4"])
        result = sqd.solve(self.h1, self.eri, (1, 1), bits, args)
        self.assertEqual(result.size, 3)
        self.assertAlmostEqual(result.rdm1[1, 1], 0)
        self.assertAlmostEqual(result.spin_square, 0)

    def test_adaptive_selection(self):
        # Only the reference was measured. Its largest coupling is to orbital 1.
        bits = BitArray.from_counts({"001001": 20}, num_bits=6)
        args = sqd.parse_args(["--spin-complete", "3", "--adaptive", "1"])
        result = sqd.solve(self.h1, self.eri, (1, 1), bits, args)
        self.assertEqual(result.size, 3)
        self.assertGreater(result.rdm1[1, 1], 0.0)
        self.assertEqual(result.rdm1[2, 2], 0.0)
        self.assertAlmostEqual(result.spin_square, 0.0)
        # A zero external residual must not be padded to the requested budget.
        with self.assertWarns(UserWarning):
            zero = sqd.solve(
                np.zeros_like(self.h1), np.zeros_like(self.eri), (1, 1), bits, args
            )
        self.assertEqual(zero.size, 1)

    def test_simulator_updates(self):
        update = sqd.prepare(self.eri, (1, 1), self.args)
        for h in (self.h1, self.h1 + np.diag([0.3, 0.0, 0.0])):
            result, extra = update(h)
            e, c = fci.direct_spin0.kernel(h, self.eri, 3, 2)
            self.assertAlmostEqual(result.energy, e, places=10)
            np.testing.assert_allclose(
                result.rdm1, fci.direct_spin0.make_rdm1(c, 3, 2), atol=1.0e-7
            )
            self.assertEqual(len(extra["samples"]), self.args.shots)

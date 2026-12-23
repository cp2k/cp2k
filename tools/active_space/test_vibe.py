"""Optional vibe-qc CI backends and method selection."""

import importlib
import io
import unittest
from contextlib import redirect_stderr
from importlib.util import find_spec

import numpy as np

fci = importlib.import_module("client-fci")
sci = importlib.import_module("client-sci")
cisd = importlib.import_module("client-cisd")


class TestBackends(unittest.TestCase):
    def test_defaults(self):
        self.assertEqual(fci.parse_args([]).backend, "pyscf")
        self.assertEqual(sci.parse_args(["--determinants", "8"]).backend, "native")
        self.assertEqual(
            sci.parse_args(["--pyscf"]), sci.parse_args(["--backend", "pyscf"])
        )
        self.assertEqual(cisd.parse_args([]).backend, "vibe")

    def test_conflicts(self):
        for client, options in [
            (fci, ["--backend", "vibe", "--uhf"]),
            (fci, ["--backend", "vibe", "--nroots", "2", "--search-roots", "1"]),
            (fci, ["--search-roots", "2"]),
            (sci, ["--backend", "vibe", "--determinants", "9", "--adaptive", "1"]),
            (sci, ["--pyscf", "--determinants", "8"]),
        ]:
            with self.subTest(options=options), redirect_stderr(
                io.StringIO()
            ), self.assertRaises(SystemExit):
                client.parse_args(options)


@unittest.skipUnless(find_spec("vibeqc"), "optional vibe-qc backend")
class TestVibeCI(unittest.TestCase):
    def test_embedding_updates(self):
        # Extended Hubbard dimer with off-site repulsion V. Swapping the
        # chemists' and physicists' ERIs changes the analytic solution.
        eri = np.zeros((2,) * 4)
        eri[0, 0, 0, 0] = eri[1, 1, 1, 1] = 1.2
        eri[0, 0, 1, 1] = eri[1, 1, 0, 0] = 0.2
        for client, options in [
            (fci, ["--backend", "vibe"]),
            (sci, ["--backend", "vibe", "--determinants", "4"]),
            (cisd, []),
        ]:
            solve = client.prepare(eri, (1, 1), client.parse_args(options))
            for t in (0.5, 0.3):
                state, _ = solve(np.array([[0.0, -t], [-t, 0.0]]))
                gap = np.sqrt(1 + 16 * t**2)
                self.assertAlmostEqual(state.energy, (1.4 - gap) / 2, places=10)
                bond = 4 * t / gap
                np.testing.assert_allclose(
                    state.rdm1, [[1, bond], [bond, 1]], atol=1e-10, rtol=0
                )

    def test_singlet_search(self):
        # Lowest M_s=0 root is a triplet at 0.2. Singlets at 0.4, 0.9 and 1.1.
        h = np.zeros((2, 2))
        eri = np.zeros((2,) * 4)
        for i in range(2):
            eri[i, i, i, i] = 1.0
            eri[i, i, 1 - i, 1 - i] = 0.3
            for j in range(2):
                eri[i, 1 - i, j, 1 - j] = 0.1
        args = fci.parse_args(["--backend", "vibe"])
        with self.assertRaisesRegex(ValueError, "singlet check"):
            fci.prepare(eri, (1, 1), args)(h)
        for avg in (False, True):
            options = ["--backend", "vibe", "--search-roots", "4", "--nroots", "2"]
            if avg:
                options.append("--state-avg")
            state, extra = fci.prepare(eri, (1, 1), fci.parse_args(options))(h)
            self.assertEqual(extra["root_indices"], [1, 2])
            np.testing.assert_allclose(extra["root_energies"], [0.4, 0.9])
            self.assertAlmostEqual(state.energy, 0.65 if avg else 0.4)
            self.assertAlmostEqual(0.5 * np.sum(eri * state.rdm2), state.energy)

    def test_truncated_spaces(self):
        # Two independent dimers have a 36-dimensional full CI space.
        h = np.zeros((4, 4))
        h[:2, 2:] = h[2:, :2] = -0.5 * np.eye(2)
        eri = np.zeros((4,) * 4)
        for i in range(4):
            j = (i + 2) % 4
            eri[i, i, i, i] = 1.2
            eri[i, i, j, j] = 0.2
        for client, options in [
            (sci, ["--backend", "vibe", "--determinants", "9"]),
            (cisd, []),
        ]:
            state, _ = client.prepare(eri, (2, 2), client.parse_args(options))(h)
            self.assertLess(state.size, 36)
            self.assertGreater(state.energy, 1.4 - np.sqrt(5))
            self.assertLess(state.residual, 1e-9)

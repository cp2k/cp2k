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
            (fci, ["--backend", "vibe", "--uhf", "--search-roots", "2"]),
            (fci, ["--backend", "vibe", "--print-ci", "0.1"]),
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

    def test_open_shell(self):
        # Both alpha orbitals are occupied. Only the beta electron can hop.
        eri = np.zeros((3, 2, 2, 2, 2))
        eri[:, 0, 0, 0, 0] = eri[:, 1, 1, 1, 1] = 0.4
        args = fci.parse_args(["--backend", "vibe", "--uhf"])
        solve = fci.prepare(eri, (2, 1), args, np.eye(2))
        for t in (0.5, -0.3):
            h = np.array([np.diag([-1.0, 0.0]), [[0, -t], [-t, 0]]])
            state, _ = solve(h)
            self.assertAlmostEqual(state.energy, -0.6 - abs(t))
            self.assertAlmostEqual(state.spin_square, 0.75)
            beta = 0.5 * np.array([[1, np.sign(t)], [np.sign(t), 1]])
            np.testing.assert_allclose(state.rdm1, [np.eye(2), beta], atol=1e-12)
            np.testing.assert_allclose(
                state.rdm2[1], np.einsum("pq,rs->pqrs", np.eye(2), beta), atol=1e-12
            )

        # On-site repulsion vanishes throughout the polarized triplet space.
        eri = np.zeros((3, 4, 4, 4, 4))
        i = np.arange(4)
        eri[:, i, i, i, i] = 1.0
        state, _ = fci.prepare(eri, (2, 0), args, np.eye(4))(np.zeros((2, 4, 4)))
        self.assertAlmostEqual(state.energy, 0.0)
        self.assertAlmostEqual(state.spin_square, 2.0)
        np.testing.assert_allclose(state.rdm2[1:], 0, atol=1e-12)

    def test_beta_rotation(self):
        # Rotating only the beta orbitals changes both ab and bb integrals,
        # but must preserve energies and spin even for a state average.
        h = np.array([[-1.2, 0.3, 0.0], [0.3, -0.5, 0.1], [0.0, 0.1, 0.7]])
        g = np.zeros((3,) * 4)
        i = np.arange(3)
        g[i, i, i, i] = [0.8, 0.5, 0.7]
        u = np.array([[0.8, -0.6, 0.0], [0.6, 0.8, 0.0], [0.0, 0.0, 1.0]])

        def rotate_beta(block):
            return np.einsum("pqrs,ri,sj->pqij", block, u, u)

        def solve(ab, bb, overlap):
            args = fci.parse_args(
                ["--backend", "vibe", "--uhf", "--nroots", "2", "--state-avg"]
            )
            roots = fci.prepare(np.stack((g, ab, bb)), (2, 2), args, overlap)
            return roots(np.stack((h, overlap.T @ h @ overlap)))

        ref, expected = solve(g, g, np.eye(3))
        ab = rotate_beta(g)
        state, extra = solve(ab, rotate_beta(ab.transpose(2, 3, 0, 1)), u)
        for key in ("root_energies", "root_spin_square"):
            np.testing.assert_allclose(extra[key], expected[key], atol=1e-11, rtol=0)
        np.testing.assert_allclose(state.rdm1[1], u.T @ ref.rdm1[1] @ u, atol=1e-11)
        np.testing.assert_allclose(state.rdm2[1], rotate_beta(ref.rdm2[1]), atol=1e-11)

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

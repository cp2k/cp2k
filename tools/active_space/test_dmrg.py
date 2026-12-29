"""DMRG spin sectors, state checks and MPS restarts."""

import importlib
import subprocess
import sys
import unittest
from functools import wraps
from importlib.util import find_spec
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

client = importlib.import_module("client-dmrg")


def isolated(test):
    # Like the socket client, run block2 in its own process. Binary wheels of
    # other optional solvers can load a different OpenMP runtime.
    @wraps(test)
    def run(self):
        if __name__ == "__main__":
            test(self)
        else:
            subprocess.run(
                [sys.executable, __file__, f"{type(self).__name__}.{test.__name__}"],
                check=True,
            )

    return run


@unittest.skipUnless(find_spec("pyblock2"), "optional block2 solver")
class TestDMRG(unittest.TestCase):
    @isolated
    def test_singlet_restart(self):
        # Extended Hubbard dimer and an empty, high-energy spectator orbital.
        g = np.zeros((3,) * 4)
        g[0, 0, 0, 0] = g[1, 1, 1, 1] = 1.2
        g[0, 0, 1, 1] = g[1, 1, 0, 0] = 0.2
        with TemporaryDirectory() as tmp:
            path = str(Path(tmp) / "state.mps")
            options = ["--sweeps", "6", "--checkpoint", path]
            for i, t in enumerate((0.5, 0.3)):
                if i:
                    options += ["--restart", path]
                args = client.parse_args(options)
                h = np.array([[0, -t, 0], [-t, 0, 0], [0, 0, 3]])
                state, info = client.prepare(g, (1, 1), args)(h)
                self.assertEqual(info["restarted"], bool(i))
                self.assertAlmostEqual(state.energy, (1.4 - np.sqrt(1 + 16 * t**2)) / 2)
                self.assertAlmostEqual(state.spin_square, 0.0)
            with self.assertRaisesRegex(ValueError, "Incompatible"):
                client.prepare(g, (2, 2), args)(h)

    @isolated
    def test_open_shell(self):
        # A doubly occupied and a singly occupied orbital in a common basis.
        h = np.diag([-2.0, -0.5, 1.0])
        g = np.zeros((3,) * 4)
        g[0, 0, 0, 0] = 0.4
        args = client.parse_args(["--uhf", "--symmetry", "su2", "--sweeps", "6"])
        solve = client.prepare(np.stack([g] * 3), (2, 1), args, np.eye(3))
        state, _ = solve(np.stack([h, h]))
        self.assertAlmostEqual(state.spin_square, 0.75)
        self.assertAlmostEqual(state.energy, -4.1)
        np.testing.assert_allclose(
            state.rdm1, [np.diag([1, 1, 0]), np.diag([1, 0, 0])], atol=1e-9
        )
        with self.assertRaisesRegex(ValueError, "Spin-dependent"):
            solve(np.stack([h, h * 2]))

    @unittest.skipUnless(find_spec("pyscf"), "optional PySCF reference")
    @isolated
    def test_separate_orbitals(self):
        # Distinct same-spin blocks and a mixed block without pair exchange symmetry.
        rng = np.random.default_rng(42)
        h = rng.normal(size=(2, 4, 4))
        h += h.swapaxes(1, 2)
        a, b = rng.normal(size=(2, 3, 4, 4)) * 0.1
        a += a.swapaxes(1, 2)
        b += b.swapaxes(1, 2)
        g = np.stack(
            [np.einsum("ipq,irs->pqrs", p, q) for p, q in ((a, a), (a, b), (b, b))]
        )
        sab = np.linalg.qr(rng.normal(size=(5, 5)))[0][:4, :4]
        fci = importlib.import_module("client-fci")
        ref, _ = fci.prepare(g, (3, 2), fci.parse_args(["--uhf"]), sab)(h)
        args = client.parse_args(["--uhf", "--bond-dimension", "64", "--sweeps", "8"])
        state, _ = client.prepare(g, (3, 2), args, sab)(h)
        self.assertAlmostEqual(state.energy, ref.energy, places=10)
        self.assertAlmostEqual(state.spin_square, ref.spin_square)
        np.testing.assert_allclose(state.rdm1, ref.rdm1, atol=1e-8, rtol=0)
        np.testing.assert_allclose(state.rdm2, ref.rdm2, atol=1e-8, rtol=0)


if __name__ == "__main__":
    unittest.main()

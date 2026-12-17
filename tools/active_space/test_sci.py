"""Run with python -m unittest discover -s tools/active_space."""

import importlib
import socket
import unittest
from concurrent.futures import ThreadPoolExecutor
from importlib.util import find_spec
from pathlib import Path
from tempfile import TemporaryDirectory

import local_spin
import numpy as np
from adaptive import external, lowest_unused_pair
from embedding import receive, serve

sci = importlib.import_module("client-sci")


class TestSCI(unittest.TestCase):
    def setUp(self):
        self.h1 = np.array([[-1.0, 0.2, 0.1], [0.2, 0.1, -0.2], [0.1, -0.2, 0.3]])
        self.eri = np.zeros((3,) * 4)
        for i in range(3):
            self.eri[i, i, i, i] = 0.5
        self.args = sci.parse_args(["--determinants", "9"])

    def test_selection(self):
        args = sci.parse_args(["--determinants", "3", "--initial", "1"])
        result = sci.solve(self.h1, self.eri, (1, 1), args)
        self.assertEqual(result.size, 3)
        self.assertGreater(result.rdm1[1, 1], 0)
        self.assertEqual(result.rdm1[2, 2], 0)
        self.assertAlmostEqual(result.spin_square, 0)
        with self.assertWarns(UserWarning):
            zero = sci.solve(
                np.zeros_like(self.h1), np.zeros_like(self.eri), (1, 1), args
            )
        self.assertEqual(zero.size, 1)
        self.assertEqual(
            lowest_unused_pair(np.array([3.0, -1.0, 1.0, 0.0]), 2, {10, 6}), 12
        )

    def test_local_spin(self):
        # A covalent two-site singlet has one spin-1/2 at each site.
        d = np.eye(2)
        gamma = np.zeros((2,) * 4)
        gamma[0, 0, 1, 1] = gamma[1, 1, 0, 0] = 1.0
        gamma[0, 1, 1, 0] = gamma[1, 0, 0, 1] = 1.0
        args = sci.parse_args(["--determinants", "4", "--spin-analysis"])
        out = local_spin.analyze(d, gamma, 0.0, args)
        np.testing.assert_allclose(out["local_spin"], [[0.75, -0.75], [-0.75, 0.75]])
        np.testing.assert_allclose(out["single_occupancies"], 1.0)

    def test_ao_centers(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "centers.dat"
            path.write_text("1..2 4\n")
            labels = local_spin.centers(path, 4)
            np.testing.assert_array_equal(labels, [0, 0, 1, 0])
            path.write_text("1..2\n2..3\n")
            with self.assertRaises(ValueError):
                local_spin.centers(path, 4)
        c = np.array([[1.0, 0.0], [0.0, 0.0], [0.0, 1.0], [0.0, 0.0]])
        sc = c.copy()
        sc[1, :] = 1.0
        p = local_spin.weights(c, sc, labels)
        np.testing.assert_array_equal(
            p, np.array([np.diag([1.0, 0.0]), np.diag([0.0, 1.0])])
        )

    @unittest.skipUnless(find_spec("pyscf"), "optional PySCF solver")
    def test_pyscf(self):
        from pyscf import fci

        args = sci.parse_args(
            ["--pyscf", "--coeff-cutoff", "1e-8", "--select-cutoff", "1e-9"]
        )
        r = sci.solve(self.h1, self.eri, (1, 1), args)
        e, c = fci.direct_spin0.kernel(self.h1, self.eri, 3, 2)
        d, g = fci.direct_spin0.make_rdm12(c, 3, 2)
        self.assertAlmostEqual(r.energy, e, places=10)
        np.testing.assert_allclose(r.rdm1, d, atol=1.0e-8)
        np.testing.assert_allclose(r.rdm2, g, atol=1.0e-8)

    @unittest.skipUnless(find_spec("pyscf"), "FCI reference")
    def test_complete_densities(self):
        from pyscf import fci

        # Two pairs exercise both same-spin exchange and mixed-spin terms.
        n = 4
        rng = np.random.default_rng(42)
        h = np.diag([-2.0, -1.0, 1.0, 2.0])
        l = rng.normal(size=(6, n, n)) * 0.1
        l = l + l.transpose(0, 2, 1)
        g = np.einsum("ipq,irs->pqrs", l, l)
        s = fci.cistring.make_strings(range(n), 2)
        result = sci.solve(h, g, (2, 2), sci.parse_args(["--determinants", "36"]))
        self.assertEqual(result.size, 36)
        energy, vector = fci.direct_spin0.kernel(h, g, n, 4)
        d, gamma = fci.direct_spin0.make_rdm12(vector, n, 4)
        self.assertAlmostEqual(result.energy, energy, places=10)
        np.testing.assert_allclose(result.rdm1, d, atol=1.0e-9)
        np.testing.assert_allclose(result.rdm2, gamma, atol=1.0e-9)

        # Check signed paths to all omitted strings against a PySCF contraction.
        basis = np.array([[3, 3], [3, 5], [5, 3], [5, 5]])
        x = np.array([0.5, -0.4, -0.4, 0.1])
        a, b, y = external(h, g, 2, basis, x)
        actual = np.zeros_like(vector)
        actual[np.searchsorted(s, a), np.searchsorted(s, b)] = y
        c = np.zeros_like(vector)
        c[:2, :2] = x.reshape(2, 2)
        heff = fci.direct_spin1.absorb_h1e(h, g, n, (2, 2), 0.5)
        expected = fci.direct_spin1.contract_2e(heff, c, n, (2, 2))
        np.testing.assert_allclose(actual, expected, atol=1.0e-12)

    @unittest.skipUnless(find_spec("pyscf"), "FCI reference")
    def test_embedding_updates(self):
        from pyscf import fci

        # Exercise two different Hamiltonians over one socket.
        def run_client(client):
            with client:
                serve(client, self.args, sci.prepare)

        server, client = socket.socketpair()
        with ThreadPoolExecutor(1) as pool, server:
            server.settimeout(30)
            task = pool.submit(run_client, client)
            server.sendall(b"STATUS      ")
            self.assertEqual(receive(server, 12, np.uint8).tobytes(), b"READY       ")
            server.sendall(b"TWOBODY     " + np.array([1, 3, 2, 1], np.int32).tobytes())
            server.sendall(self.eri.tobytes(order="F"))
            self.assertEqual(receive(server, 12, np.uint8).tobytes(), b"RECEIVED    ")
            for h in (self.h1, self.h1 + np.diag([0.3, 0.0, 0.0])):
                server.sendall(b"STATUS      ")
                self.assertEqual(
                    receive(server, 12, np.uint8).tobytes(), b"READY       "
                )
                server.sendall(
                    b"ONEBODY     " + np.float64(9.0).tobytes() + h.tobytes(order="F")
                )
                self.assertEqual(
                    receive(server, 12, np.uint8).tobytes(), b"HAVEDATA    "
                )
                server.sendall(b"GETDENSITY  ")
                energy = receive(server, 1)[0]
                density = receive(server, (3, 3))
                e, c = fci.direct_spin0.kernel(h, self.eri, 3, 2)
                self.assertAlmostEqual(energy, e, places=10)
                np.testing.assert_allclose(
                    density, fci.direct_spin0.make_rdm1(c, 3, 2), atol=1.0e-7
                )
            server.sendall(b"QUIT        ")
            task.result()

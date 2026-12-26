"""FCI state averaging and spin-channel conventions."""

import importlib
import socket
import unittest
from concurrent.futures import ThreadPoolExecutor
from importlib.util import find_spec

import numpy as np
from embedding import receive, serve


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

    def test_ensemble_socket(self):
        # The two paired configurations cross at P = diag(1.5, 0.5).
        # The open-shell singlet is one hartree higher at that field.
        args = self.fci.parse_args([])
        g = np.zeros((2,) * 4)
        g[0, 0, 1, 1] = g[1, 1, 0, 0] = 1
        target = np.diag([1.5, 0.5])
        p = np.diag([2.0, 0.0])

        def run_client(client):
            with client:
                serve(client, args, self.fci.prepare, self.fci.prepare_ensemble)

        server, client = socket.socketpair()
        with ThreadPoolExecutor(1) as pool, server:
            server.settimeout(30)
            task = pool.submit(run_client, client)
            server.sendall(b"ENSEMBLE    " + np.int32(0).tobytes())
            server.sendall(np.array([1e-10, 1e-8, 1e-7]).tobytes())
            server.sendall(
                np.array([1, 2, 2, 1], np.int32).tobytes() + g.tobytes(order="F")
            )
            self.assertEqual(receive(server, 12, np.uint8).tobytes(), b"RECEIVED    ")
            for step in range(12):
                h = 0.1 * (p - target)
                server.sendall(
                    b"ONEBODY     "
                    + np.float64(3.0).tobytes()
                    + h.tobytes(order="F")
                    + p.tobytes(order="F")
                )
                self.assertEqual(
                    receive(server, 12, np.uint8).tobytes(), b"HAVEDATA    "
                )
                server.sendall(b"GETDENSITY  ")
                energy = receive(server, 1)[0]
                density = receive(server, (2, 2))
                count = receive(server, 1, np.int32)[0]
                if count:
                    self.assertGreater(step, 0)
                    self.assertEqual(count, 2)
                    self.assertLessEqual(receive(server, 1)[0], 1e-10)
                    np.testing.assert_allclose(
                        receive(server, count), [0.25, 0.75], atol=1e-9
                    )
                    self.assertAlmostEqual(energy, 0.0)
                    np.testing.assert_allclose(density, target, atol=1e-9)
                    np.testing.assert_allclose(density, p, atol=1e-7)
                    break
                p = density
            else:
                self.fail("Ensemble not verified")
            server.sendall(b"QUIT        ")
            task.result()

    def test_ensemble_spin_projection(self):
        # Opposite fields favor a spin-contaminated determinant. Projecting
        # the Hamiltonian into the doublet space changes its lowest energy.
        args = self.fci.parse_args(["--uhf"])
        h = np.array([np.diag([-1.0, 0.0, 1.0]), np.diag([1.0, 0.0, -1.0])])
        g = np.zeros((3,) * 5)
        for i in range(3):
            g[:, i, i, i, i] = 10
        for roks, energy, spin in ((False, -2.0, 1.75), (True, -2 / np.sqrt(3), 0.75)):
            solve = self.fci.prepare_ensemble(
                g, (2, 1), args, np.eye(3), roks, 1e-10, 1e-8, 1e-7
            )
            p = np.array([np.diag([1.0, 1.0, 0.0]), np.diag([0.0, 0.0, 1.0])])
            for _ in range(12):
                result, extra = solve(h, p, 0.0)
                if extra:
                    break
                p = result.rdm1
            self.assertIn("ensemble_weights", extra)
            self.assertAlmostEqual(result.energy, energy)
            self.assertAlmostEqual(result.spin_square, spin)

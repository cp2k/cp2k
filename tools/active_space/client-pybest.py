#!/usr/bin/env python3
"""Pair coupled cluster doubles with PyBEST in CP2K's restricted active space."""

import argparse
from contextlib import chdir
from math import comb
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from embedding import Solution, check_positive, connect, socket_options, validate


def densities(state, optimize):
    """Expand PyBEST's response densities in CP2K's spatial orbital order."""
    occupations = state.dm_1.array
    dm = np.diag(2 * occupations)
    direct = state.dm_2["pqpq"].array
    pair = state.dm_2["ppqq"].array
    # In chemists' order the direct, exchange and pair-transfer terms
    # coincide on p=q. PyBEST splits that diagonal between the two blocks.
    p, q = np.indices(direct.shape)
    gamma = np.zeros((len(dm),) * 4)
    gamma[p, p, q, q] = 4 * direct
    gamma[p, q, q, p] -= 2 * direct
    # Symmetrize the left/right pair response for a real Hamiltonian.
    gamma[p, q, p, q] += pair + pair.T
    if optimize:
        u = state.orb_a.coeffs
        dm = u @ dm @ u.T
        gamma = np.einsum("pi,qj,rk,sl,ijkl->pqrs", u, u, u, u, gamma, optimize=True)
    return dm, gamma


def equation_residual(solver, state, one, two, optimize):
    """Check the final pair, multiplier and, if optimized, orbital equations."""
    # PyBEST clears the Hamiltonian cache before returning the solution.
    if optimize:
        one, two = solver.transform_integrals(one, two, state.orb_a, None)
    solver.update_hamiltonian("scf" if optimize else "nonscf", two, one)
    residuals = [
        solver.vector_function_geminal(state.t_p.array.ravel()),
        solver.vector_function_lagrange(state.l_p.array.ravel()),
    ]
    if optimize:
        residuals.append(solver.compute_orbital_gradient().array)
    return np.linalg.norm(np.concatenate(residuals))


def prepare(eri, nelec, args):
    n = len(eri)
    if nelec[0] != nelec[1] or not 0 < nelec[0] < n:
        raise ValueError("PyBEST requires a partially occupied restricted singlet")

    # Even a failed import can register PyBEST's exit hook, which deletes
    # pybest-temp relative to the working directory at process exit.
    if Path("pybest-temp").exists():
        raise FileExistsError("Run in a separate directory to protect pybest-temp")
    with TemporaryDirectory(dir=".") as scratch, chdir(scratch):
        import pybest as pb

        pb.filemanager.keep_temp = True
        pb.log.level = pb.log.silent

    electrons = sum(nelec)
    lf = pb.DenseLinalgFactory(n)
    occ = pb.AufbauOccModel(lf, nel=electrons, ncore=0)
    two = lf.create_four_index(label="eri")
    two.assign(eri.swapaxes(1, 2))  # (pq|rs) -> <pr|qs>
    overlap = lf.create_two_index(label="olp")
    overlap.assign_diagonal(1.0)
    orb = lf.create_orbital()
    orb.assign_coeffs(np.eye(n))
    optimize = args.method == "oo-pccd"

    def solve(h1):
        one = lf.create_two_index(label="one")
        one.assign(h1)
        solver = (pb.ROOpCCD if optimize else pb.RpCCD)(lf, occ)
        options = {}
        if optimize:
            # Leave room for amplitude and multiplier errors in the joint norm.
            tol = min(1e-7, 0.1 * args.residual_tol)
            options = {
                "checkpoint": -1,
                "thresh": {"energy": 1e-11, "gradientnorm": tol, "gradientmax": tol},
            }
        # PyBEST temporarily dumps the ERIs to disk. CP2K includes inactive
        # orbital contributions in h1 and adds the constant energy itself.
        with TemporaryDirectory(dir=".") as scratch, chdir(scratch):
            state = solver(one, two, orb, overlap, e_core=0.0, warning=True, **options)
        if optimize and not state.converged:
            raise ValueError("PyBEST orbital optimization did not converge")
        residual = equation_residual(solver, state, one, two, optimize)
        dm, gamma = densities(state, optimize)
        s2 = electrons * (4 - electrons) / 4 - 0.5 * np.einsum("pqqp", gamma)
        result = Solution(
            state.e_tot, dm, gamma, comb(n, nelec[0]), s2, residual, (dm / 2, dm / 2)
        )
        validate(result, h1, eri, nelec, args, f"PyBEST {args.method}")
        # Start the next potential in the last converged orbital basis.
        orb.assign_coeffs(state.orb_a)
        return result, {"method": args.method, "orbitals": state.orb_a.coeffs}

    return solve


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    socket_options(parser, bitstrings=False)
    parser.add_argument(
        "--method",
        choices=("pccd", "oo-pccd"),
        default="pccd",
        help="Use fixed CP2K orbitals (pccd) or optimize within the active space (oo-pccd)",
    )
    args = parser.parse_args(argv)
    check_positive(parser, args)
    return args


if __name__ == "__main__":
    connect(parse_args(), prepare)

#!/usr/bin/env python3
"""PySCF full CI reference for CP2K active-space socket calculations."""

import argparse
from math import comb

import numpy as np
from embedding import Solution, check_positive, connect, socket_options, validate
from pyscf.fci import cistring, direct_spin0, direct_uhf


def unrestricted_state(solver, c, n, nelec, sab):
    """Contract spin operators with the supplied alpha-beta orbital overlap."""
    dm, gamma = solver.make_rdm12s(c, n, nelec)
    ms = (nelec[0] - nelec[1]) / 2
    exchange = np.einsum("pqrs,ps,qr", gamma[1], sab, sab, optimize=True)
    s2 = ms**2 + sum(nelec) / 2 - exchange
    return np.asarray(dm), np.asarray(gamma), s2


def check_unrestricted(result, h1, eri, nelec, args):
    d, g = result.rdm1, result.rdm2
    energy = np.sum(h1 * d) + sum(
        f * np.sum(a * b) for f, a, b in zip((0.5, 1.0, 0.5), eri, g, strict=True)
    )
    if not np.isfinite(energy) or not np.isclose(
        energy, result.energy, atol=1.0e-9, rtol=0.0
    ):
        raise ValueError("Inconsistent unrestricted density matrices")
    if not np.allclose(d, d.swapaxes(1, 2), atol=1.0e-9, rtol=0.0) or not np.allclose(
        np.trace(d, axis1=1, axis2=2), nelec, atol=1.0e-8, rtol=0.0
    ):
        raise ValueError("Invalid spin populations")
    if not result.residual <= args.residual_tol or not np.isfinite(result.spin_square):
        raise ValueError("Unconverged unrestricted FCI state")


def print_configurations(vec, n, nelec, threshold):
    """Write large amplitudes without constructing the product list of occupations."""
    for i, row in enumerate(vec):
        for j in np.flatnonzero(abs(row) >= threshold):
            alpha = cistring.addr2str(n, nelec[0], i)
            beta = cistring.addr2str(n, nelec[1], int(j))
            label = "".join(
                "0ud2"[((alpha >> k) & 1) + 2 * ((beta >> k) & 1)] for k in range(n)
            )
            print(f"  {label} {row[j]:+.9f}")


def prepare(eri, nelec, args, sab=None):
    n = eri.shape[-1]
    na, nb = (comb(n, i) for i in nelec)
    maximum = na * nb
    if not args.uhf:
        maximum -= comb(n, nelec[0] + 1) * comb(n, nelec[1] - 1)
    if args.nroots > maximum:
        raise ValueError("Requested more roots than available states")

    def solve(h1):
        solver = direct_uhf.FCI() if args.uhf else direct_spin0.FCI()
        # A dense diagonalization can mix degenerate singlets and triplets,
        # causing the singlet filter to skip a root. Use symmetric guesses.
        e, c = solver.kernel(
            h1,
            eri,
            n,
            nelec,
            nroots=args.nroots,
            tol=1.0e-13,
            max_cycle=250,
            davidson_only=not args.uhf,
        )
        energies = np.atleast_1d(e)
        vectors = [c] if args.nroots == 1 else c
        if (
            not np.all(solver.converged)
            or len(energies) != args.nroots
            or not np.isfinite(energies).all()
        ):
            raise ValueError("FCI did not converge for all requested roots")
        heff = solver.absorb_h1e(h1, eri, n, nelec, 0.5)
        residuals = []
        spins = []
        for i, (energy, vec) in enumerate(zip(energies, vectors, strict=True)):
            residual = np.linalg.norm(
                solver.contract_2e(heff, vec, n, nelec) - energy * vec
            )
            if args.uhf:
                d, g, s2 = unrestricted_state(solver, vec, n, nelec, sab)
                result = Solution(energy, d, g, vec.size, s2, residual, tuple(d))
                check_unrestricted(result, h1, eri, nelec, args)
                print(
                    f"FCI root {i}: {energy:.14f} Ha, <S^2> {s2:.8g}, residual {residual:.3g} Ha"
                )
            else:
                d, g = solver.make_rdm12(vec, n, nelec)
                s2 = solver.spin_square(vec, n, nelec)[0]
                result = Solution(energy, d, g, vec.size, s2, residual, (d / 2, d / 2))
                validate(result, h1, eri, nelec, args, f"FCI root {i}")
            residuals.append(residual)
            spins.append(s2)
            if args.print_ci:
                print_configurations(vec, n, nelec, args.print_ci)
            if not i:
                dm = d.copy()
                gamma = g.copy()
            elif args.state_avg:
                dm += d
                gamma += g
        count = args.nroots if args.state_avg else 1
        dm /= count
        gamma /= count
        blocks = tuple(dm) if args.uhf else (dm / 2, dm / 2)
        extra = {
            "root_energies": energies,
            "root_spin_square": spins,
            "root_residuals": residuals,
            "averaged_roots": count,
        }
        if args.uhf:
            extra["overlap_ab"] = sab
        return (
            Solution(
                energies[:count].mean(),
                dm,
                gamma,
                na * nb,
                np.mean(spins[:count]),
                max(residuals[:count]),
                blocks,
            ),
            extra,
        )

    return solve


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    socket_options(parser)
    parser.add_argument(
        "--uhf", action="store_true", help="Receive separate alpha and beta orbitals"
    )
    parser.add_argument("--nroots", type=int, default=1, help="Number of lowest states")
    parser.add_argument(
        "--print-ci",
        type=float,
        metavar="CUTOFF",
        help="Print occupations with |CI coefficient| at least CUTOFF",
    )
    parser.add_argument(
        "--state-avg",
        action="store_true",
        help="Return equal-weight energy and densities",
    )
    args = parser.parse_args(argv)
    check_positive(parser, args, "nroots", "print_ci")
    if args.uhf and args.spin_analysis:
        parser.error("Local spins require restricted singlets")
    return args


if __name__ == "__main__":
    connect(parse_args(), prepare)

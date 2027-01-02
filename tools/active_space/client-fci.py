#!/usr/bin/env python3
"""Full CI in the active orbitals supplied by CP2K."""

import argparse
from math import comb

import numpy as np
from embedding import (
    Solution,
    check_positive,
    check_unrestricted,
    connect,
    socket_options,
    unrestricted_state,
    validate,
)


def print_configurations(vec, n, nelec, threshold):
    """Write large amplitudes without constructing the product list of occupations."""
    from pyscf.fci import cistring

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
    if args.backend == "vibe" and not args.uhf:
        from vibe_ci import prepare_casci

        return prepare_casci(eri, nelec, args)

    def pyscf_roots(h1):
        from pyscf.fci import direct_spin0, direct_uhf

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
        for energy, vec in zip(energies, vectors, strict=True):
            residual = np.linalg.norm(
                solver.contract_2e(heff, vec, n, nelec) - energy * vec
            )
            if args.uhf:
                d, g, s2 = unrestricted_state(solver, vec, n, nelec, sab)
            else:
                d, g = solver.make_rdm12(vec, n, nelec)
                s2 = solver.spin_square(vec, n, nelec)[0]
            if args.print_ci:
                print_configurations(vec, n, nelec, args.print_ci)
            yield energy, d, g, s2, residual

    if args.backend == "vibe":
        from vibe_ci import prepare_spin_casci

        roots = prepare_spin_casci(eri, nelec, args, sab)
    else:
        roots = pyscf_roots

    def solve(h1):
        energies = np.empty(args.nroots)
        residuals = []
        spins = []
        for i, (energy, d, g, s2, residual) in zip(
            range(args.nroots), roots(h1), strict=True
        ):
            energies[i] = energy
            blocks = tuple(d) if args.uhf else (d / 2, d / 2)
            result = Solution(energy, d, g, na * nb, s2, residual, blocks)
            if args.uhf:
                check_unrestricted(result, h1, eri, nelec, args)
                print(
                    f"FCI root {i}: {energy:.14f} Ha, <S^2> {s2:.8g}, residual {residual:.3g} Ha"
                )
            else:
                validate(result, h1, eri, nelec, args, f"FCI root {i}")
            residuals.append(residual)
            spins.append(s2)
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


def prepare_ensemble(eri, nelec, args, sab, roks, gap, eps_e, eps_p):
    if args.backend != "pyscf" or args.nroots != 1 or args.state_avg or args.print_ci:
        raise ValueError(
            "FCI_ENSEMBLE requires PySCF without fixed roots, --state-avg or --print-ci"
        )
    from fci_ensemble import Ensemble, PySCFSpace

    return Ensemble(PySCFSpace(eri, nelec, args, sab, roks), gap, eps_e, eps_p)


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    socket_options(parser)
    parser.add_argument("--backend", choices=("pyscf", "vibe"), default="pyscf")
    parser.add_argument(
        "--search-roots",
        type=int,
        help="Number of M_s=0 roots to search for singlets with vibe-qc",
    )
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
    check_positive(parser, args, "nroots", "print_ci", "search_roots")
    if args.backend == "vibe":
        if args.print_ci:
            parser.error("--print-ci requires the PySCF backend")
        if args.uhf and args.search_roots:
            parser.error("--search-roots is for restricted singlets")
        args.search_roots = args.search_roots or args.nroots
        if args.search_roots < args.nroots:
            parser.error("--search-roots must be at least --nroots")
    elif args.search_roots:
        parser.error("--search-roots requires --backend vibe")
    if args.uhf and args.spin_analysis:
        parser.error("Local spins require restricted singlets")
    return args


if __name__ == "__main__":
    connect(parse_args(), prepare, prepare_ensemble)

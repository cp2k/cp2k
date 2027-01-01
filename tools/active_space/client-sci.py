#!/usr/bin/env python3
"""Classical selected configuration interaction for CP2K's restricted socket."""

import argparse
from itertools import combinations
from math import comb

import numpy as np
from adaptive import classical_seed, expand
from embedding import (
    Solution,
    check_positive,
    check_space,
    connect,
    socket_options,
    solve_selected,
    validate,
)


def pyscf_solve(h1, eri, nelec, args):
    """Threshold-selected PySCF singlet, independent of the residual selection."""
    from pyscf.fci import direct_spin1, selected_ci, selected_ci_spin0

    n = len(h1)
    solver = selected_ci_spin0.SCI()
    solver.ci_coeff_cutoff = args.coeff_cutoff
    solver.select_cutoff = args.select_cutoff
    energy, c = solver.kernel(h1, eri, n, nelec, tol=1e-13, max_cycle=250)
    integrals = direct_spin1.absorb_h1e(h1, eri, n, nelec, 0.5)
    hc = selected_ci.contract_2e(integrals, c, n, nelec)
    residual = np.linalg.norm(hc - energy * c)
    dm, gamma = solver.make_rdm12(c, n, nelec)
    s2 = solver.spin_square(c, n, nelec)[0]
    return Solution(energy, dm, gamma, c.size, s2, residual, (dm / 2, dm / 2))


def solve(h1, eri, nelec, args):
    """Build a fresh selected space for each embedding potential."""
    n = len(h1)
    check_space(n, nelec)
    if args.backend == "vibe":
        from vibe_ci import truncated_ci

        result = truncated_ci(h1, eri, nelec, target=args.determinants)
    elif args.backend == "pyscf":
        result = pyscf_solve(h1, eri, nelec, args)
    else:
        pairs = nelec[0]
        budget = args.determinants
        if budget >= comb(n, pairs) ** 2:
            # A disconnected occupation need never appear in the residual.
            # When the full space fits, include it regardless of connectivity.
            strings = np.array(
                [sum(1 << i for i in occ) for occ in combinations(range(n), pairs)],
                dtype=np.int64,
            )
            basis = np.column_stack(
                (np.repeat(strings, len(strings)), np.tile(strings, len(strings)))
            )
        else:
            initial = args.initial or max(1, budget >> args.adaptive)
            selected = classical_seed(h1, eri, pairs, initial)
            basis = expand(
                h1,
                eri,
                pairs,
                selected,
                budget,
                args.adaptive,
                args.spin_tol,
                args.residual_tol,
            )
        result = solve_selected(h1, eri, pairs, basis)
    return validate(result, h1, eri, nelec, args, "SCI")


def prepare(eri, nelec, args):
    return lambda h1: (solve(h1, eri, nelec, args), {})


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    socket_options(parser)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument(
        "--backend", choices=("native", "pyscf", "vibe"), default="native"
    )
    modes.add_argument(
        "--pyscf",
        dest="backend",
        action="store_const",
        const="pyscf",
        help="Alias for --backend pyscf",
    )
    parser.add_argument(
        "--determinants",
        type=int,
        metavar="N",
        help="Determinant budget (native) or selection target (vibe-qc)",
    )
    parser.add_argument(
        "--adaptive", type=int, metavar="STEPS", help="Residual expansions (default 3)"
    )
    parser.add_argument(
        "--initial",
        type=int,
        metavar="N",
        help="Initial coupling budget (1 for the reference alone)",
    )
    parser.add_argument(
        "--coeff-cutoff", type=float, help="PySCF coefficient cutoff (default 5e-3)"
    )
    parser.add_argument(
        "--select-cutoff", type=float, help="PySCF selection cutoff (default 5e-5)"
    )
    args = parser.parse_args(argv)
    check_positive(
        parser,
        args,
        "determinants",
        "adaptive",
        "initial",
        "coeff_cutoff",
        "select_cutoff",
    )
    if args.backend != "native" and (args.adaptive or args.initial):
        parser.error("--adaptive and --initial require the native backend")
    if args.backend == "pyscf":
        if args.determinants:
            parser.error(
                "--determinants is incompatible with PySCF threshold selection"
            )
        args.coeff_cutoff = args.coeff_cutoff or 5e-3
        args.select_cutoff = args.select_cutoff or 5e-5
    else:
        if not args.determinants:
            parser.error("--determinants is required for native and vibe-qc selection")
        if args.coeff_cutoff or args.select_cutoff:
            parser.error("Threshold selection requires --backend pyscf")
    if args.backend == "native":
        args.adaptive = args.adaptive or 3
        if args.initial and args.initial > args.determinants:
            parser.error("--initial must not exceed --determinants")
    return args


if __name__ == "__main__":
    connect(parse_args(), prepare)

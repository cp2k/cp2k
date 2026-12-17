#!/usr/bin/env python3
"""Sample-based quantum diagonalization for CP2K's restricted QISKIT socket."""

import argparse
import json
from collections import Counter
from functools import partial
from math import comb
from pathlib import Path

import numpy as np
from adaptive import expand
from embedding import (
    Solution,
    check_positive,
    check_space,
    connect,
    socket_options,
    solve_selected,
    validate,
)
from pyscf.fci import direct_spin1, selected_ci
from qiskit import QuantumCircuit
from qiskit.primitives import BitArray
from qiskit_sqd.fermion import diagonalize_fermionic_hamiltonian, solve_sci_batch
from spin_complete import spin_assignments


def determinants(samples, n, pairs, budget):
    """Rank spatial occupations, keeping all M_S=0 assignments or none."""
    counts = Counter()
    for word, count in samples.get_int_counts().items():
        alpha, beta = word & ((1 << n) - 1), word >> n
        if alpha.bit_count() == beta.bit_count() == pairs:
            counts[alpha & beta, alpha ^ beta] += count
    if not counts:
        raise ValueError("No sample has the requested alpha and beta electron counts")
    ref = (1 << pairs) - 1
    counts.pop((ref, 0), None)
    yield ref, ref
    remaining = budget - 1
    for double, single in sorted(counts, key=lambda x: (-counts[x], x)):
        k = single.bit_count() // 2
        size = comb(2 * k, k)
        if size > remaining:
            break
        remaining -= size
        yield from spin_assignments(double, single)


def read_counts(path, norb):
    """Qiskit counts, beta on the left, orbital zero at the right of each block."""
    counts = json.loads(path.read_text())
    if not isinstance(counts, dict) or not counts:
        raise ValueError("Expected a nonempty JSON object of bitstrings and counts")
    for bits, count in counts.items():
        if len(bits) != 2 * norb or set(bits) - {"0", "1"}:
            raise ValueError(f"Expected untapered bitstrings with {2*norb} bits")
        if type(count) is not int or count <= 0:
            raise ValueError("Counts must be positive integers")
    return BitArray.from_counts(counts, num_bits=2 * norb)


def sample(h1, eri, nelec, shots, evolution_time, steps, seed):
    """Sample a number-conserving product formula for the current Hamiltonian."""
    import ffsim

    n = len(h1)
    # Truncated interactions need not be positive semidefinite.
    ham = ffsim.DoubleFactorizedHamiltonian.from_molecular_hamiltonian(
        ffsim.MolecularHamiltonian(h1, eri), cholesky=False
    )
    circuit = QuantumCircuit(2 * n)
    circuit.append(ffsim.qiskit.PrepareHartreeFockJW(n, nelec), range(2 * n))
    circuit.append(
        ffsim.qiskit.SimulateTrotterDoubleFactorizedJW(
            ham, evolution_time, n_steps=steps, order=1
        ),
        range(2 * n),
    )
    circuit.measure_all()
    sampler = ffsim.qiskit.FfsimSampler(seed=seed)
    return sampler.run([circuit], shots=shots).result()[0].data.meas


def product_solve(h1, eri, nelec, samples, args):
    n = len(h1)
    bits = samples.to_bool_array()
    valid = (bits[:, :n].sum(axis=1) == nelec[1]) & (
        bits[:, n:].sum(axis=1) == nelec[0]
    )
    if not valid.any():
        raise ValueError("No sample has the requested alpha and beta electron counts")

    # Restart the RNG on each embedding step to avoid artificial density noise.
    result = diagonalize_fermionic_hamiltonian(
        h1,
        eri,
        samples,
        args.batch_size,
        n,
        nelec,
        num_batches=args.batches,
        max_iterations=args.iterations,
        symmetrize_spin=True,
        include_configurations=[(1 << nelec[0]) - 1],
        max_dim=args.max_dim,
        seed=args.seed,
        sci_solver=partial(
            solve_sci_batch,
            spin_sq=0.0,
            tol=1e-13,
            tol_residual=1e-10,
            lindep=1e-19,
            max_cycle=250,
        ),
    )
    state = result.sci_state
    # Check the eigenproblem in the sampled space, not in the full CI basis.
    coefficients = selected_ci.as_SCIvector(
        state.amplitudes, (state.ci_strs_a, state.ci_strs_b)
    )
    integrals = direct_spin1.absorb_h1e(h1, eri, n, nelec, 0.5)
    hc = selected_ci.contract_2e(integrals, coefficients, n, nelec)
    residual = np.linalg.norm(hc - result.energy * coefficients)
    return Solution(
        result.energy,
        result.rdm1,
        result.rdm2,
        state.amplitudes.size,
        state.spin_square(),
        residual,
        state.rdm(rank=1),
    )


def solve(h1, eri, nelec, samples, args):
    """Return energy and densities of the same selected singlet."""
    n = len(h1)
    if samples.num_bits != 2 * n or samples.shape:
        raise ValueError("Expected one occupation sample set of width 2 * norb")
    check_space(n, nelec)
    if args.spin_complete is not None:
        steps = args.adaptive or 0
        cap = args.spin_complete
        initial = list(determinants(samples, n, nelec[0], max(1, cap >> steps)))
        strings = expand(
            h1, eri, nelec[0], initial, cap, steps, args.spin_tol, args.residual_tol
        )
        result = solve_selected(h1, eri, nelec[0], strings)
    else:
        result = product_solve(h1, eri, nelec, samples, args)
    return validate(result, h1, eri, nelec, args, "SQD")


def prepare(eri, nelec, args):
    counts = read_counts(args.counts, len(eri)) if args.counts else None

    def update(h1):
        bits = counts
        if bits is None:
            bits = sample(h1, eri, nelec, args.shots, args.time, args.steps, args.seed)
        return solve(h1, eri, nelec, bits, args), {"samples": bits.array}

    return update


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    socket_options(parser)
    group = parser.add_mutually_exclusive_group()
    group.add_argument(
        "--counts", type=Path, help="Reuse Qiskit JSON counts in a fixed orbital basis"
    )
    group.add_argument(
        "--shots", type=int, default=4096, help="Simulator shots per embedding step"
    )
    parser.add_argument(
        "--time", type=float, default=1.0, help="Circuit evolution time in atomic units"
    )
    parser.add_argument("--steps", type=int, default=2, help="Product formula steps")
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument(
        "--batch-size", type=int, help="Shots per product batch (default 256)"
    )
    parser.add_argument("--batches", type=int, help="Product batches (default 1)")
    parser.add_argument(
        "--iterations", type=int, help="Maximum SQD recovery iterations (default 5)"
    )
    selection = parser.add_mutually_exclusive_group()
    selection.add_argument(
        "--max-dim", type=int, help="Maximum number of strings per spin"
    )
    selection.add_argument(
        "--spin-complete",
        type=int,
        metavar="N",
        help="Rank spatial occupations by counts and keep at most N determinants including all spin assignments",
    )
    parser.add_argument(
        "--adaptive",
        type=int,
        metavar="STEPS",
        help="Residual expansions of the spin-complete sampled space",
    )
    args = parser.parse_args(argv)
    check_positive(
        parser,
        args,
        "shots",
        "steps",
        "time",
        "batch_size",
        "batches",
        "iterations",
        "max_dim",
        "spin_complete",
        "adaptive",
    )
    if args.seed < 0:
        parser.error("seed must be nonnegative")
    if args.adaptive is not None and args.spin_complete is None:
        parser.error("--adaptive requires --spin-complete N")
    if args.spin_complete is not None and any(
        x is not None for x in (args.batch_size, args.batches, args.iterations)
    ):
        parser.error(
            "--spin-complete uses the full sample, not batches or recovery iterations"
        )
    args.batch_size = args.batch_size or 256
    args.batches = args.batches or 1
    args.iterations = args.iterations or 5
    return args


if __name__ == "__main__":
    connect(parse_args(), prepare)

#!/usr/bin/env python3
"""Statevector UCCSD-VQE for CP2K active-space socket calculations."""

import argparse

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
from pyscf.fci import cistring, direct_spin1, direct_uhf
from qiskit.primitives import StatevectorEstimator
from qiskit.quantum_info import Statevector
from qiskit_algorithms import VQE
from qiskit_nature.second_q.circuit.library import HartreeFock, UCCSD
from qiskit_nature.second_q.hamiltonians import ElectronicEnergy
from qiskit_nature.second_q.mappers import ParityMapper
from scipy.optimize import minimize


def parity_indices(n, nelec, reduced):
    """Map PySCF determinant addresses to Qiskit parity-basis indices."""
    alpha, beta = (cistring.make_strings(range(n), k) for k in nelec)
    indices = alpha[:, None] | (beta[None, :] << n)
    # Each qubit stores the parity of all occupations up to and including it.
    shift = 1
    while shift < 2 * n:
        indices ^= indices << shift
        shift *= 2
    if reduced:
        # ParityMapper removes the fixed alpha and total parity qubits.
        mask = (1 << (n - 1)) - 1
        return (indices & mask) | (((indices >> n) & mask) << (n - 1))
    return indices & ((1 << (2 * n)) - 1)


def prepare(eri, nelec, args, sab=None):
    n = eri.shape[-1]
    if 2 * n > 63:
        raise ValueError("Too many qubits for statevector indexing")
    mapper = ParityMapper(num_particles=nelec if args.two_qubit_reduce else None)
    reference = HartreeFock(n, nelec, mapper)
    circuit = UCCSD(n, nelec, mapper, reps=args.reps, initial_state=reference)
    if not circuit.num_parameters:
        raise ValueError("UCCSD requires at least one allowed excitation")
    # Expand the commuting Pauli terms of each excitation once, rather than
    # exponentiating its matrix at every optimizer evaluation.
    circuit = circuit.decompose(reps=2)
    indices = parity_indices(n, nelec, args.two_qubit_reduce)
    point = np.zeros(circuit.num_parameters)
    solver = direct_uhf.FCI() if args.uhf else direct_spin1.FCI()
    # CP2K sends chemists' integrals (aa, ab, bb). Qiskit Nature takes
    # physicists' integrals and expects the mixed block in beta-alpha order.
    if args.uhf:
        aa, ab, bb = eri
        ba = np.moveaxis(ab.transpose(2, 3, 0, 1), 1, 3)
        bb = np.moveaxis(bb, 1, 3)
    else:
        aa = eri
        bb = ba = None
    aa = np.moveaxis(aa, 1, 3)

    def optimize(fun, x0, jac=None, bounds=None):
        result = minimize(
            fun,
            x0,
            method="L-BFGS-B",
            jac="3-point",
            bounds=bounds,
            options={"maxiter": args.maxiter, "gtol": 1e-8, "ftol": 1e-13, "maxls": 40},
        )
        if not result.success:
            raise RuntimeError(f"VQE optimization failed: {result.message}")
        return result

    def solve(h1):
        a, b = h1 if args.uhf else (h1, None)
        hamiltonian = ElectronicEnergy.from_raw_integrals(
            a, aa, b, bb, ba, auto_index_order=False
        )
        operator = mapper.map(hamiltonian.second_q_op())
        vqe = VQE(StatevectorEstimator(), circuit, optimize, initial_point=point.copy())
        optimum = vqe.compute_minimum_eigenvalue(operator)
        energy = float(optimum.eigenvalue.real)
        state = Statevector.from_instruction(
            circuit.assign_parameters(optimum.optimal_point)
        )
        ci = state.data[indices]
        ci *= np.exp(-1j * np.angle(ci.flat[np.argmax(abs(ci))]))
        if (
            not np.isclose(np.linalg.norm(ci), 1, atol=1e-9, rtol=0)
            or np.max(abs(ci.imag)) > 1e-9
        ):
            raise ValueError("VQE state is not real in the requested particle sector")
        ci = np.ascontiguousarray(ci.real)

        # PySCF only contracts the optimized state. It never diagonalizes H.
        heff = solver.absorb_h1e(h1, eri, n, nelec, 0.5)
        residual = np.linalg.norm(solver.contract_2e(heff, ci, n, nelec) - energy * ci)
        extra = {"parameters": optimum.optimal_point, "initial_point": point.copy()}
        if args.uhf:
            d, g, s2 = unrestricted_state(solver, ci, n, nelec, sab)
            result = Solution(energy, d, g, ci.size, s2, residual, tuple(d))
            check_unrestricted(result, h1, eri, nelec, args)
            extra["overlap_ab"] = sab
            print(
                f"VQE: {energy:.14f} Ha, <S^2> {s2:.8g}, residual {residual:.3g} Ha",
                flush=True,
            )
        else:
            d, g = solver.make_rdm12(ci, n, nelec)
            s2 = solver.spin_square(ci, n, nelec)[0]
            result = Solution(energy, d, g, ci.size, s2, residual, (d / 2, d / 2))
            validate(result, h1, eri, nelec, args, "VQE")
        point[:] = optimum.optimal_point
        return result, extra

    return solve


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    socket_options(parser)
    # A variational minimum need not be an eigenvector in the full space.
    parser.set_defaults(residual_tol=None)
    parser.add_argument(
        "--uhf", action="store_true", help="Receive separate alpha and beta orbitals"
    )
    parser.add_argument(
        "--two-qubit-reduce",
        action="store_true",
        help="Remove both fixed parity qubits",
    )
    parser.add_argument("--reps", type=int, default=1, help="Number of UCCSD layers")
    parser.add_argument(
        "--maxiter",
        type=int,
        default=300,
        help="Maximum L-BFGS-B iterations per potential",
    )
    args = parser.parse_args(argv)
    check_positive(parser, args, "maxiter", "reps")
    if args.uhf and args.spin_analysis:
        parser.error("Local spins require restricted singlets")
    return args


if __name__ == "__main__":
    connect(parse_args(), prepare)

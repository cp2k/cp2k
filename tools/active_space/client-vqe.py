#!/usr/bin/env python3
"""Statevector VQE and ADAPT-VQE for CP2K active-space socket calculations."""

import argparse
from io import BytesIO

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
from qiskit import qpy
from qiskit.primitives import StatevectorEstimator
from qiskit.quantum_info import Statevector
from qiskit_algorithms import AdaptVQE, VQE
from qiskit_algorithms.minimum_eigensolvers.adapt_vqe import TerminationCriterion
from qiskit_nature.second_q.circuit.library import (
    HartreeFock,
    PUCCD,
    PUCCSD,
    SUCCD,
    UCCSD,
)
from qiskit_nature.second_q.hamiltonians import ElectronicEnergy
from qiskit_nature.second_q.mappers import ParityMapper
from scipy.optimize import minimize

ANSATZ = {"uccsd": UCCSD, "puccd": PUCCD, "puccsd": PUCCSD, "succd": SUCCD}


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
    circuit = ANSATZ[args.ansatz](
        n, nelec, mapper, reps=args.reps, initial_state=reference
    )
    if not circuit.num_parameters:
        raise ValueError("The chosen ansatz requires at least one allowed excitation")
    if not args.adapt:
        # Expand the commuting Pauli terms only once for a fixed circuit.
        circuit = circuit.decompose(reps=2)
    indices = parity_indices(n, nelec, args.two_qubit_reduce)
    point = np.zeros(0 if args.adapt else circuit.num_parameters)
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

    def adapt(operator, extra):
        # A new embedding potential can change the operator order.
        # Select afresh from the same pool, starting at Hartree-Fock.
        adaptive = AdaptVQE(
            VQE(StatevectorEstimator(), circuit, optimize),
            operators=circuit.operators,
            initial_state=reference,
            max_iterations=args.adapt_maxiter,
            gradient_threshold=args.adapt_gradient,
            eigenvalue_threshold=args.adapt_energy,
        )
        optimum = adaptive.compute_minimum_eigenvalue(operator)
        if optimum.termination_criterion != TerminationCriterion.CONVERGED:
            raise RuntimeError(
                f"ADAPT-VQE failed: {optimum.termination_criterion.value}"
            )
        extra["adapt_iterations"] = optimum.num_iterations
        extra["adapt_max_gradient"] = abs(optimum.final_max_gradient)
        print(
            f"ADAPT-VQE: {optimum.num_iterations} iterations, "
            f"{len(optimum.optimal_point)} parameters, "
            f"last maximum gradient {abs(optimum.final_max_gradient):.3e}",
            flush=True,
        )
        if args.output:
            # The parameters alone do not identify an adaptive circuit.
            stream = BytesIO()
            qpy.dump(optimum.optimal_circuit, stream)
            extra["circuit_qpy"] = np.frombuffer(stream.getvalue(), dtype=np.uint8)
        return optimum

    def solve(h1):
        a, b = h1 if args.uhf else (h1, None)
        hamiltonian = ElectronicEnergy.from_raw_integrals(
            a, aa, b, bb, ba, auto_index_order=False
        )
        operator = mapper.map(hamiltonian.second_q_op())
        extra = {
            "ansatz": args.ansatz,
            "adapt": args.adapt,
            "initial_point": point.copy(),
        }
        if args.adapt:
            optimum = adapt(operator, extra)
        else:
            vqe = VQE(
                StatevectorEstimator(), circuit, optimize, initial_point=point.copy()
            )
            optimum = vqe.compute_minimum_eigenvalue(operator)
        energy = float(optimum.eigenvalue.real)
        state = Statevector.from_instruction(
            optimum.optimal_circuit.assign_parameters(optimum.optimal_point)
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
        extra["parameters"] = optimum.optimal_point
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
        if not args.adapt:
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
    parser.add_argument(
        "--ansatz",
        choices=ANSATZ,
        default="uccsd",
        help="Fixed circuit or ADAPT operator pool",
    )
    parser.add_argument("--adapt", action="store_true", help="Use ADAPT-VQE")
    parser.add_argument(
        "--adapt-maxiter", type=int, help="ADAPT selection steps (default 100)"
    )
    parser.add_argument(
        "--adapt-gradient", type=float, help="ADAPT gradient threshold (default 1e-7)"
    )
    parser.add_argument(
        "--adapt-energy",
        type=float,
        help="ADAPT energy change threshold in Ha (default 1e-12)",
    )
    parser.add_argument(
        "--reps", type=int, default=1, help="Number of fixed UCC layers"
    )
    parser.add_argument(
        "--maxiter",
        type=int,
        default=300,
        help="Maximum iterations per L-BFGS-B optimization",
    )
    args = parser.parse_args(argv)
    check_positive(
        parser,
        args,
        "maxiter",
        "reps",
        "adapt_maxiter",
        "adapt_gradient",
        "adapt_energy",
    )
    if args.uhf and args.ansatz != "uccsd":
        parser.error("Two spin channels require --ansatz uccsd")
    if args.adapt:
        if args.reps != 1:
            parser.error("--reps is only available for fixed circuits")
        args.adapt_maxiter = args.adapt_maxiter or 100
        args.adapt_gradient = args.adapt_gradient or 1e-7
        args.adapt_energy = args.adapt_energy or 1e-12
        if min(args.adapt_gradient, args.adapt_energy) < 1e-15:
            parser.error("ADAPT thresholds must be at least 1e-15")
    elif args.adapt_maxiter or args.adapt_gradient or args.adapt_energy:
        parser.error("ADAPT options require --adapt")
    if args.uhf and args.spin_analysis:
        parser.error("Local spins require restricted singlets")
    return args


if __name__ == "__main__":
    connect(parse_args(), prepare)

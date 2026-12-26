"""Shared active-space solver interface for the CP2K Unix socket."""

import socket
import time
import warnings
from dataclasses import dataclass
from pathlib import Path

import local_spin
import numpy as np
from spin_complete import solve_space


@dataclass
class Trial:
    """A density proposal for the next field, without a physical two-body density."""

    energy: float
    rdm1: np.ndarray


@dataclass
class Solution:
    energy: float
    rdm1: np.ndarray
    rdm2: np.ndarray
    size: int
    spin_square: float
    residual: float
    rdm1s: tuple[np.ndarray, np.ndarray]


def solve_selected(h1, eri, pairs, strings):
    energy, dm, gamma, s2, residual = solve_space(h1, eri, pairs, strings)
    return Solution(energy, dm, gamma, len(strings), s2, residual, (dm / 2, dm / 2))


def check_space(n, nelec):
    if nelec[0] != nelec[1] or not 0 < nelec[0] < n <= 63:
        raise ValueError(
            "Expected a partially occupied restricted singlet with at most 63 spatial orbitals"
        )


def validate(result, h1, eri, nelec, args, label):
    n = len(h1)
    dm, gamma = result.rdm1, result.rdm2
    if gamma.shape != (n,) * 4 or dm.shape != (n, n) or not np.isfinite(gamma).all():
        raise ValueError("Invalid active-space density matrices")
    contracted = np.einsum("pq,pq", h1, dm) + 0.5 * np.einsum("pqrs,pqrs", eri, gamma)
    if not np.isclose(result.energy, contracted, rtol=1e-10, atol=1e-10):
        raise ValueError("Inconsistent energy and density matrices")
    if not np.allclose(
        np.einsum("pqrr->pq", gamma), (sum(nelec) - 1) * dm, atol=1e-8, rtol=0
    ):
        raise ValueError("Inconsistent one- and two-particle density matrices")
    if result.size == 1:
        warnings.warn(
            "Only the reference determinant was retained. Check the selection settings."
        )
    s2 = result.spin_square
    if not np.isfinite(s2) or abs(s2) > args.spin_tol:
        raise ValueError(f"{label} state fails the singlet check: <S^2> = {s2:.8g}")
    residual = result.residual
    if not np.isfinite(residual) or (
        args.residual_tol is not None and residual > args.residual_tol
    ):
        raise ValueError(f"Projected residual {residual:.3g} Ha exceeds tolerance")
    if not (
        np.isfinite(result.energy)
        and np.isfinite(dm).all()
        and np.allclose(dm, dm.T, atol=1e-9, rtol=0)
        and abs(dm.trace() - sum(nelec)) < 1e-8
    ):
        raise ValueError("Invalid energy or one-particle density matrix")
    print(
        f"{label}: active energy {result.energy:.14f} Ha, "
        f"determinants {result.size}, <S^2> {s2:.8g}, "
        f"trace {dm.trace():.9f}, residual {residual:.3e} Ha",
        flush=True,
    )
    return result


def unrestricted_state(solver, c, n, nelec, sab):
    """Contract spin operators with the supplied alpha-beta orbital overlap."""
    dm, gamma = solver.make_rdm12s(c, n, nelec)
    return np.asarray(dm), np.asarray(gamma), spin_square(gamma[1], nelec, sab)


def spin_square(gamma_ab, nelec, sab):
    ms = (nelec[0] - nelec[1]) / 2
    exchange = np.einsum("pqrs,ps,qr", gamma_ab, sab, sab, optimize=True)
    return ms**2 + sum(nelec) / 2 - exchange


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
    if (
        not np.isfinite(result.residual)
        or (args.residual_tol is not None and result.residual > args.residual_tol)
        or not np.isfinite(result.spin_square)
    ):
        raise ValueError("Invalid or unconverged unrestricted state")


def receive(sock, shape, dtype=np.float64):
    """Read exactly one native-endian, column-major CP2K array."""
    data = np.empty(shape, dtype=dtype, order="F")
    buf = memoryview(data.ravel(order="F")).cast("B")
    while buf:
        received = sock.recv_into(buf)
        if not received:
            raise EOFError("CP2K closed the active-space socket during a transfer")
        buf = buf[received:]
    return data


def receive_one_body(sock, n, unrestricted):
    first = receive(sock, (n, n))
    return np.stack([first, receive(sock, (n, n))]) if unrestricted else first


def serve(sock, args, prepare, prepare_ensemble=None):
    """Prepare a solver once and solve each new embedding potential."""
    eri = result = None
    while True:
        command = receive(sock, 12, np.uint8).tobytes().rstrip()
        if command == b"QUIT":
            return
        if command == b"STATUS":
            sock.sendall(b"HAVEDATA    " if result is not None else b"READY       ")
        elif command in (b"TWOBODY", b"ENSEMBLE") and eri is None:
            ensemble = command == b"ENSEMBLE"
            if ensemble:
                if prepare_ensemble is None:
                    raise ValueError("This client does not support FCI_ENSEMBLE")
                roks = receive(sock, 1, np.int32)[0]
                gap, eps_e, eps_p = receive(sock, 3)
                if roks not in (0, 1) or not (
                    np.isfinite([gap, eps_e, eps_p]).all()
                    and gap > 0
                    and eps_e >= 0
                    and eps_p > 0
                ):
                    raise ValueError("Invalid FCI_ENSEMBLE settings")
            nspin, n, electrons, mult = map(int, receive(sock, 4, np.int32))
            unrestricted = getattr(args, "uhf", False)
            if nspin != (2 if unrestricted else 1):
                raise ValueError("CP2K spin channels do not match the solver")
            if not unrestricted and (mult != 1 or electrons % 2):
                raise ValueError("Expected a restricted singlet (one spin channel)")
            if not 0 < electrons < 2 * n:
                raise ValueError("Invalid active space")
            if n > 63 and getattr(args, "bitstrings", True):
                raise ValueError("Determinant bit strings support at most 63 orbitals")
            if mult < 1 or (electrons + mult - 1) % 2:
                raise ValueError("Invalid electron count and multiplicity")
            na = (electrons + mult - 1) // 2
            nelec = na, electrons - na
            if na > n or na > electrons:
                raise ValueError("Multiplicity outside the active space")
            if unrestricted:
                eri = np.stack([receive(sock, (n,) * 4) for _ in range(3)])
                sab = receive(sock, (n, n))
                if not np.isfinite(sab).all():
                    raise ValueError("Invalid alpha-beta overlap")
            else:
                eri = receive(sock, (n,) * 4)
            if not np.isfinite(eri).all():
                raise ValueError("Nonfinite two-electron integrals")
            if ensemble:
                solve = prepare_ensemble(
                    eri,
                    nelec,
                    args,
                    sab if unrestricted else None,
                    bool(roks),
                    gap,
                    eps_e,
                    eps_p,
                )
            elif unrestricted:
                solve = prepare(eri, nelec, args, sab)
            else:
                solve = prepare(eri, nelec, args)
            sock.sendall(b"RECEIVED    ")
        elif command == b"ONEBODY" and eri is not None and result is None:
            inactive = receive(sock, 1)[0]
            h1 = receive_one_body(sock, n, unrestricted)
            if not np.isfinite(inactive) or not np.isfinite(h1).all():
                raise ValueError("Nonfinite embedding potential or inactive energy")
            transpose = h1.swapaxes(-1, -2)
            if not np.allclose(h1, transpose, atol=1.0e-9, rtol=0.0):
                raise ValueError("The embedding potential is not symmetric")
            h1 = 0.5 * (h1 + transpose)
            if ensemble:
                pin = receive_one_body(sock, n, unrestricted)
                result, extra = solve(h1, pin, inactive)
                if isinstance(result, Trial):
                    sock.sendall(b"HAVEDATA    ")
                    continue
            else:
                result, extra = solve(h1)
            if args.spin_analysis:
                extra.update(
                    local_spin.analyze(
                        result.rdm1, result.rdm2, result.spin_square, args
                    )
                )
            if args.output:
                # The dimension of a pair space can exceed uint64. Keep the
                # exact count readable with np.load's default allow_pickle=False.
                count = result.size
                if count > np.iinfo(np.uint64).max:
                    count = str(count)
                np.savez_compressed(
                    args.output,
                    h1=h1,
                    eri=eri,
                    inactive=inactive,
                    energy=result.energy,
                    rdm1=result.rdm1,
                    rdm2=result.rdm2,
                    rdm1s=result.rdm1s,
                    determinants=count,
                    spin_square=result.spin_square,
                    projected_residual=result.residual,
                    **extra,
                )
            sock.sendall(b"HAVEDATA    ")
        elif command == b"GETDENSITY" and result is not None:
            sock.sendall(np.float64(result.energy).tobytes())
            for block in (result.rdm1 if unrestricted else (result.rdm1,)):
                sock.sendall(np.asarray(block, dtype=np.float64).tobytes(order="F"))
            if ensemble:
                if isinstance(result, Trial):
                    sock.sendall(np.int32(0).tobytes())
                else:
                    weights = np.asarray(extra["ensemble_weights"], dtype=np.float64)
                    sock.sendall(np.int32(len(weights)).tobytes())
                    sock.sendall(np.float64(extra["ensemble_width"]).tobytes())
                    sock.sendall(weights.tobytes())
            result = None
        else:
            raise ValueError(f"Unexpected active-space command {command!r}")


def socket_options(parser, *, bitstrings=True):
    parser.set_defaults(bitstrings=bitstrings)
    parser.add_argument(
        "--spin-analysis",
        action="store_true",
        help="Report local spins for each potential",
    )
    local_spin.options(parser)
    parser.add_argument("--socket", default="embedding_socket", help="CP2K Unix socket")
    parser.add_argument(
        "--wait", type=float, default=600, help="Connection wait in seconds"
    )
    parser.add_argument(
        "--spin-tol", type=float, default=1e-5, help="Maximum absolute singlet <S^2>"
    )
    parser.add_argument(
        "--residual-tol",
        type=float,
        default=1e-6,
        help="Maximum projected residual norm in hartree",
    )
    parser.add_argument(
        "--output",
        type=Path,
        help="Overwrite an NPZ with the latest Hamiltonian and densities",
    )


def check_positive(parser, args, *names):
    if any((args.centers, args.orbitals, args.overlap)) and not args.spin_analysis:
        parser.error("Spin projection options require --spin-analysis")
    if bool(args.orbitals) != bool(args.overlap) or (
        args.orbitals and not args.centers
    ):
        parser.error("AO projection requires --centers, --orbitals and --overlap")
    for name in ("wait", "spin_tol", "residual_tol", *names):
        value = getattr(args, name)
        if value is not None and (not np.isfinite(value) or value <= 0):
            parser.error(f"{name} must be finite and positive")


def connect(args, prepare, prepare_ensemble=None):
    deadline = time.monotonic() + args.wait
    with socket.socket(socket.AF_UNIX, socket.SOCK_STREAM) as sock:
        while True:
            try:
                sock.connect(args.socket)
                break
            except (FileNotFoundError, ConnectionRefusedError):
                if time.monotonic() >= deadline:
                    raise TimeoutError(f"CP2K socket not ready: {args.socket}")
                time.sleep(0.2)
        serve(sock, args, prepare, prepare_ensemble)

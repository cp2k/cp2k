"""Spin-complete selection and diagonalization for a restricted singlet."""

from itertools import combinations

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh


def spin_assignments(double, single):
    orbitals = [1 << i for i in range(single.bit_length()) if single & (1 << i)]
    for up in combinations(orbitals, len(orbitals) // 2):
        alpha = sum(up)
        yield double | alpha, double | (single ^ alpha)


def pair_maps(strings, n, pairs, same):
    """Group two-electron removals by their common (N-2)-electron determinant."""
    occ = np.arange(n)
    indices = np.flatnonzero((strings[:, :, None] >> occ) & 1) % n
    occupied = indices.reshape(len(strings), 2, pairs)
    if same:
        i, j = np.triu_indices(pairs, 1)
    else:
        i, j = np.indices((pairs, pairs)).reshape(2, -1)
    p = occupied[:, 0, i]
    q = occupied[:, 0 if same else 1, j]
    a = strings[:, 0, None] ^ (1 << p)
    b = np.broadcast_to(strings[:, 1, None], a.shape)
    if same:
        a ^= 1 << q
    else:
        b = b ^ (1 << q)
    # Overall phase cancels between bra and ket. Only removal parity matters.
    phase = np.broadcast_to(1 - 2 * ((i + j) % 2), p.shape)
    det = np.broadcast_to(np.arange(len(strings))[:, None], p.shape)
    order = np.lexsort((a.ravel(), b.ravel()))
    changes = (np.diff(a.ravel()[order]) != 0) | (np.diff(b.ravel()[order]) != 0)
    group = np.cumsum(np.r_[False, changes])
    return group, det.ravel()[order], (p * n + q).ravel()[order], phase.ravel()[order]


def projected_operators(h1, eri, pairs, strings):
    """Build the physical Hamiltonian and spin operator only on selected pairs."""
    n = len(h1)
    size = len(strings)
    # Absorb h into the opposite-spin term. Each electron has 'pairs' partners.
    unit = np.eye(n)
    mixed = (
        eri
        + (np.einsum("pq,rs->pqrs", h1, unit) + np.einsum("pq,rs->pqrs", unit, h1))
        / pairs
    )
    antisym = eri - eri.transpose(0, 3, 2, 1)
    ham = sparse.csr_matrix((size, size))
    spin = sparse.eye(size, format="csr") * pairs
    maps = []
    for same, config in ((False, strings), (True, strings), (True, strings[:, ::-1])):
        if same and pairs == 1:
            continue
        group, det, orb, sign = pair_maps(config, n, pairs, same)
        maps.append((group, det, orb, sign))
        integrals = (
            (antisym if same else mixed).transpose(0, 2, 1, 3).reshape(n * n, n * n)
        )
        # Within each group connect all possible bra and ket removals.
        counts = np.bincount(group)
        lengths = counts[group]
        left = np.repeat(np.arange(len(det)), lengths)
        # Local column of each pair, offset by the start of its group.
        right = np.arange(len(left)) - (np.cumsum(lengths) - lengths)[left]
        right += (np.cumsum(counts) - counts)[group[left]]
        ij = det[left], det[right]
        phase = sign[left] * sign[right]
        values = phase * integrals[orb[left], orb[right]]
        ham += sparse.csr_matrix((values, ij), shape=ham.shape)
        if not same:
            # At M_S=0, S^2 = N/2 minus the alpha-beta exchange operator.
            swap = orb[left] == (orb[right] % n) * n + orb[right] // n
            spin -= sparse.csr_matrix(
                (phase[swap], (ij[0][swap], ij[1][swap])), shape=ham.shape
            )
        del left, right, ij, phase, values
    return ham, spin, maps


def diagonalize(h1, eri, pairs, strings):
    ham, spin, maps = projected_operators(h1, eri, pairs, strings)
    size = len(strings)
    if size == 1:
        x = np.ones(1)
    else:
        # Lift every S>=1 eigenstate above the reference using a Gershgorin bound
        # on H. Spin completion ensures that the penalty preserves singlets.
        lower = np.min(ham.diagonal() * 2 - np.asarray(abs(ham).sum(axis=1)).ravel())
        penalty = (ham[0, 0] - lower) * 0.5 + 1e-4
        _, vectors = eigsh(
            ham + penalty * spin,
            k=1,
            which="SA",
            tol=1e-13,
            v0=np.random.default_rng(0).standard_normal(size),
        )
        x = vectors[:, 0]
    hx = ham @ x
    energy = float(x @ hx)
    residual = float(np.linalg.norm(hx - energy * x))
    s2 = float(x @ (spin @ x))
    return energy, x, s2, residual, maps


def solve_space(h1, eri, pairs, strings):
    n = len(h1)
    energy, x, s2, residual, maps = diagonalize(h1, eri, pairs, strings)
    gamma = np.zeros_like(eri, dtype=float)
    for idx, (group, det, orb, sign) in enumerate(maps):
        # The two-particle density is the Gram matrix of annihilated states.
        b = sparse.csr_matrix(
            (sign * x[det], (group, orb)), shape=(group[-1] + 1, n * n)
        )
        if idx:
            b = b - b[:, np.arange(n * n).reshape(n, n).T.ravel()]
        block = (b.T @ b).toarray().reshape((n,) * 4).transpose(0, 2, 1, 3)
        gamma += block
        if idx == 0:
            gamma += block.transpose(2, 3, 0, 1)
    dm = np.einsum("pqrr->pq", gamma) / (2 * pairs - 1)
    return energy, dm, gamma, s2, residual

"""Residual-driven expansion of spin-complete determinant spaces."""

from heapq import heappop, heappush
from math import comb

import numpy as np
from scipy import sparse
from spin_complete import diagonalize, spin_assignments


def neighbors(strings, n, pairs):
    """Single-spin substitutions and their fermionic phases."""
    bits = 1 << np.arange(n)
    occ = (strings[:, None] & bits) != 0
    rem = np.nonzero(occ)[1].reshape(len(strings), pairs)
    add = np.nonzero(~occ)[1].reshape(len(strings), n - pairs)
    i = np.repeat(rem, n - pairs, axis=1)
    a = np.tile(add, (1, pairs))
    rows = np.arange(len(strings))[:, None]
    parity = np.cumsum(occ, axis=1)
    sign = 1 - 2 * ((parity[rows, a] - parity[rows, i] - (i > a)) % 2)
    return strings[:, None] ^ bits[i] ^ bits[a], a, i, sign, occ, rem, add


def single_spin(h, eri, strings, pairs):
    """Sparse one-spin Hamiltonian from one- and two-orbital substitutions."""
    n = len(h)
    link, a, i, sign, occ, rem, add = neighbors(strings, n, pairs)
    fock = np.einsum("pqkk->kpq", eri) - np.einsum("pkkq->kpq", eri)
    v = (occ @ fock.reshape(n, -1)).reshape(-1, n, n)
    diag = occ @ np.diag(h) + 0.5 * np.einsum("ijj,ij->i", v, occ)
    one = sign * (h[a, i] + v[np.arange(len(strings))[:, None], a, i])
    r, s = np.triu_indices(pairs, 1)
    u, w = np.triu_indices(n - pairs, 1)
    size = len(strings)
    m = n - pairs
    first = np.repeat(r, len(u)) * m + np.tile(u, len(r))
    second = np.repeat(s, len(u)) * m + np.tile(w, len(r))
    dest = link[:, first] ^ link[:, second] ^ strings[:, None]
    # The second substitution sees the occupancy changed by the first.
    p, q = add[:, u][:, None, :], add[:, w][:, None, :]
    j, k = rem[:, r][:, :, None], rem[:, s][:, :, None]
    phase = sign[:, first] * sign[:, second]
    phase *= 1 - 2 * ((j < q) ^ (p < k)).reshape(size, -1)
    two = phase * (eri[p, j, q, k] - eri[p, k, q, j]).reshape(size, -1)
    out = np.column_stack((strings, link, dest))
    values = np.column_stack((diag, one, two))
    return out, values, a, i, sign, rem


def external(h, eri, pairs, basis, x):
    """Apply H to a singlet and accumulate contributions before squaring."""
    n = len(h)
    s, idx = np.unique(basis.ravel(), return_inverse=True)
    ia, ib = idx.reshape(-1, 2).T
    out, val, a, i, sign, diag = single_spin(h, eri, s, pairs)
    # Compress one-spin addresses to the connected strings only.
    addresses = np.unique(out)
    addr = np.searchsorted(addresses, out)
    ids = np.searchsorted(addresses, s)
    left = sparse.csr_matrix(
        (val.ravel(), addr.ravel(), np.arange(len(s) + 1) * out.shape[1]),
        shape=(len(s), len(addresses)),
    )
    c = sparse.csr_matrix((x, (ia, ids[ib])), shape=left.shape)
    same = left.T @ c
    nlink = a.shape[1]
    # Include occupied diagonal links for the opposite-spin Coulomb terms.
    op = np.column_stack((a * n + i, diag * (n + 1)))
    phase = np.column_stack((sign, np.ones_like(diag)))
    targets = np.column_stack(
        (addr[:, 1 : nlink + 1], np.broadcast_to(ids[:, None], diag.shape))
    )
    eri = eri.reshape(n * n, n * n)
    # Block the outer spin dimension to bound temporary storage.
    by_alpha = np.argsort(ia)
    offsets = np.searchsorted(ia[by_alpha], np.arange(len(s) + 1))
    blocks = []
    for lo in range(0, len(s), 32):
        hi = min(lo + 32, len(s))
        part = by_alpha[offsets[lo] : offsets[hi]]
        alpha, beta = ia[part], ib[part]
        rows = targets[alpha]
        cols = targets[beta]
        values = eri[op[alpha, :, None], op[beta, None, :]]
        values *= (x[part, None] * phase[alpha])[:, :, None]
        values *= phase[beta, None, :]
        blocks.append(
            sparse.csr_matrix(
                (
                    values.ravel(),
                    (
                        np.broadcast_to(rows[:, :, None], values.shape).ravel(),
                        np.broadcast_to(cols[:, None, :], values.shape).ravel(),
                    ),
                ),
                shape=same.shape,
            )
        )
    while len(blocks) > 1:
        blocks = [
            blocks[i] + blocks[i + 1] if i + 1 < len(blocks) else blocks[i]
            for i in range(0, len(blocks), 2)
        ]
    # Singlet coefficients are symmetric under alpha/beta interchange.
    y = (same + same.T + blocks[0]).tocoo()
    return addresses[y.row], addresses[y.col], y.data


def ranked_groups(h, eri, pairs, basis, x):
    """Rank external spatial occupations by squared residual per determinant."""
    a, b, y = external(h, eri, pairs, basis, x)
    if not len(y):
        return
    double, single = a & b, a ^ b
    present = {(int(a & b), int(a ^ b)) for a, b in basis}
    order = np.lexsort((single, double))
    d, t = double[order], single[order]
    start = np.r_[0, np.flatnonzero((d[:-1] != d[1:]) | (t[:-1] != t[1:])) + 1]
    weight = np.add.reduceat(y[order] ** 2, start)
    sizes = np.array([comb(i, i // 2) for i in range(len(h) + 1)], np.int64)
    count = sizes[np.bitwise_count(t[start])]
    for k in np.argsort(-weight / count, kind="stable"):
        key = int(d[start[k]]), int(t[start[k]])
        if key not in present and weight[k] > 0:
            yield key, int(count[k])


def extend(h, eri, pairs, selected, x, limit):
    """Retain the entire current space and never split an occupation."""
    basis = np.asarray(selected, dtype=np.int64)
    for (double, single), size in ranked_groups(h, eri, pairs, basis, x):
        if len(selected) + size <= limit:
            selected.extend(spin_assignments(double, single))
            if len(selected) == limit:
                break


def classical_seed(h, eri, pairs, limit):
    """Select by direct couplings, then propagate the retained H|ref> residual."""
    ref = (1 << pairs) - 1
    selected = [(ref, ref)]
    if limit <= 1:
        return selected
    extend(h, eri, pairs, selected, np.ones(1), limit)
    if len(selected) == limit or len(selected) == 1:
        return selected
    a, b, y = external(h, eri, pairs, np.array(selected[:1]), np.ones(1))
    amplitudes = dict(zip(zip(a, b, strict=True), y, strict=True))
    x = np.array([0.0] + [amplitudes.get(d, 0.0) for d in selected[1:]])
    extend(h, eri, pairs, selected, x / np.linalg.norm(x), limit)
    # All open-shell groups have even size. Fill a final odd slot by
    # one-body energy without enumerating the closed-shell CI space.
    if len(selected) == limit - 1:
        used = {a for a, b in selected if a == b}
        unused = lowest_unused_pair(np.diag(h), pairs, used)
        if unused is not None:
            selected.append((unused, unused))
    return selected


def lowest_unused_pair(levels, pairs, used):
    """Find the cheapest unused paired occupation by ordered substitutions."""
    order = np.argsort(levels, kind="stable")
    start = tuple(range(pairs))
    queue = []
    seen = set()

    def insert(indices):
        if indices not in seen:
            seen.add(indices)
            occ = sorted(int(order[i]) for i in indices)
            key = sum(levels[i] for i in occ), sum(1 << i for i in occ)
            heappush(queue, (*key, indices))

    insert(start)
    while queue:
        _, bits, occ = heappop(queue)
        if bits not in used:
            return bits
        for i, j in enumerate(occ):
            if j + 1 < (occ[i + 1] if i + 1 < pairs else len(levels)):
                insert(occ[:i] + (j + 1,) + occ[i + 1 :])
    return None


def expand(h, eri, pairs, selected, budget, steps, spin_tol, residual_tol):
    """Reoptimize the singlet before each expansion of a spin-complete space."""
    steps = min(steps, (budget - 1).bit_length())
    for step in range(steps - 1, -1, -1):
        limit = budget >> step
        if limit <= len(selected):
            continue
        basis = np.asarray(selected, dtype=np.int64)
        _, x, s2, res, maps = diagonalize(h, eri, pairs, basis)
        del maps
        if not (abs(s2) <= spin_tol and res <= residual_tol):
            raise ValueError("Unconverged intermediate singlet")
        extend(h, eri, pairs, selected, x, limit)
    return np.asarray(selected, dtype=np.int64)

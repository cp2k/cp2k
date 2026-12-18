"""Local spin analysis of a real restricted singlet in an orthonormal active space."""

import argparse
from pathlib import Path

import numpy as np
from scipy import sparse


def centers(path, count):
    """Read disjoint one-based inclusive ranges. Retain all unassigned functions."""
    labels = np.full(count, -1)
    group = 0
    for line in path.read_text().splitlines():
        fields = line.partition("#")[0].split()
        if not fields:
            continue
        for field in fields:
            start, sep, end = field.partition("..")
            lo, hi = int(start), int(end) if sep else int(start)
            if not 1 <= lo <= hi <= count or np.any(labels[lo - 1 : hi] >= 0):
                raise ValueError(f"Overlapping or invalid spin center: {field}")
            labels[lo - 1 : hi] = group
        group += 1
    if not group:
        raise ValueError("No spin centers")
    labels[labels < 0] = group
    return labels


def orbitals(path, n):
    """Read the last CP2K spherical MO block, printed with active columns only."""
    indices = []
    blocks = {}
    with path.open() as stream:
        for line in stream:
            if "SPHERICAL EIGENVECTORS" in line:
                indices = []
                blocks = {}
                continue
            row = line.split()
            if len(row) < 2 or row[0] != "MO|":
                continue
            if all(x.isdigit() for x in row[1:]):
                indices = [int(x) for x in row[1:]]
                for i in indices:
                    if i in blocks:
                        raise ValueError("Repeated MO index")
                    blocks[i] = []
            elif row[1].isdigit() and indices:
                if len(row) != 5 + len(indices):
                    raise ValueError("Malformed CP2K MO row")
                for i, x in zip(indices, row[5:], strict=True):
                    if int(row[1]) != len(blocks[i]) + 1:
                        raise ValueError("Incomplete CP2K MO block")
                    blocks[i].append(float(x))
    if len(blocks) != n or not all(blocks.values()):
        raise ValueError("Print exactly the active orbitals, in active-space order")
    return np.array(list(blocks.values())).T


def apply_overlap(path, c):
    """Stream CP2K's native binary upper triangle, without forming a dense AO matrix."""
    record = np.dtype(
        [("start", "i4"), ("i", "i4"), ("j", "i4"), ("s", "f8"), ("end", "i4")]
    )
    data = np.memmap(path, mode="r", dtype=record)
    sc = np.zeros_like(c)
    for k in range(0, len(data), 1000000):
        part = data[k : k + 1000000]
        if np.any(part["start"] != 16) or np.any(part["end"] != 16):
            raise ValueError("Expected CP2K binary S_CSR_WRITE records")
        i, j = part["i"] - 1, part["j"] - 1
        if np.any(i > j):
            raise ValueError("Expected upper-triangular overlap")
        s = sparse.coo_matrix((part["s"], (i, j)), shape=(len(c), len(c)))
        sc += s @ c + s.T @ c - s.diagonal()[:, None] * c
    return sc


def weights(c, sc, labels):
    """One-sided Mulliken weights, C.T S I_A C, in active space."""
    if c.shape != sc.shape or labels.shape != (len(c),):
        raise ValueError("Incompatible orbitals or center labels")
    p = np.asarray([sc[labels == i].T @ c[labels == i] for i in np.unique(labels)])
    if not np.allclose(p.sum(axis=0), np.eye(c.shape[1]), atol=2.0e-7, rtol=0):
        raise ValueError("Active orbitals are not S-orthonormal")
    return p


def moments(d, gamma, p):
    """Mayer-Matito partition, not the raw spin product over a region."""
    n = len(d)
    if (
        any(np.iscomplexobj(x) for x in (d, gamma, p))
        or d.shape != (n, n)
        or gamma.shape != (n,) * 4
        or p.shape[1:] != (n, n)
    ):
        raise ValueError("Expected real active-space matrices")
    if not np.allclose(
        np.einsum("pqrr->pq", gamma), (np.trace(d) - 1) * d, atol=1.0e-7, rtol=0
    ):
        raise ValueError("Inconsistent one- and two-particle density matrices")
    # Spin-summed Gamma[p,q,r,s] = sum_ab <p_a^+ r_b^+ s_b q_a>.
    # Subtract both disconnected contractions for equal alpha and beta densities.
    lam = gamma - np.einsum("pq,rs->pqrs", d, d) + 0.5 * np.einsum("ps,rq->pqrs", d, d)
    kernel = -0.25 * lam - 0.5 * lam.swapaxes(1, 3)
    left = p.reshape(len(p), n * n)
    right = p.transpose(0, 2, 1).reshape(len(p), n * n)
    cumulant = left @ kernel.reshape(n * n, n * n) @ right.T
    local = cumulant + np.diag(0.75 * np.einsum("aij,ji->a", p, d - 0.5 * d @ d))
    return cumulant, local


def options(parser):
    parser.add_argument(
        "--centers", type=Path, help="One line of orbital or AO ranges per center"
    )
    parser.add_argument(
        "--orbitals", type=Path, help="CP2K MO printout for active orbitals"
    )
    parser.add_argument(
        "--overlap", type=Path, help="Binary upper-triangular S_CSR_WRITE file"
    )


def analyze(d, gamma, s2, args):
    if (args.orbitals is None) != (args.overlap is None):
        raise ValueError("Specify both --orbitals and --overlap")
    if args.orbitals:
        c = orbitals(args.orbitals, len(d))
        sc = apply_overlap(args.overlap, c)
        if not args.centers:
            raise ValueError("AO analysis requires --centers")
    else:
        c = sc = np.eye(len(d))
    labels = centers(args.centers, len(c)) if args.centers else np.arange(len(c))
    p = weights(c, sc, labels)
    cumulant, local = moments(d, gamma, p)
    if not np.allclose(local, local.T, rtol=0, atol=1.0e-7) or not np.isclose(
        local.sum(), s2, atol=1.0e-7, rtol=0
    ):
        raise ValueError("The spin partition is inconsistent with the total spin")
    natural = np.linalg.eigvalsh(d)[::-1]
    singles = np.diag(d) - np.einsum("iiii->i", gamma)
    print("Natural occupations", natural)
    print("Single occupancies in active orbital order", singles)
    print("Local S^2 (diagonal) and spin correlations", local, sep="\n")
    return {
        "local_spin": local,
        "spin_cumulant": cumulant,
        "center_labels": labels + 1,
        "natural_occupations": natural,
        "single_occupancies": singles,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("state", type=Path)
    parser.add_argument("--output", type=Path)
    options(parser)
    args = parser.parse_args()
    with np.load(args.state) as state:
        if state["rdm1"].ndim != 2:
            parser.error("Local spins require restricted singlets")
        result = analyze(state["rdm1"], state["rdm2"], state["spin_square"], args)
    if args.output:
        target = (
            args.output
            if str(args.output).endswith(".npz")
            else Path(str(args.output) + ".npz")
        )
        if args.state.resolve() == target.resolve() or (
            target.exists() and target.samefile(args.state)
        ):
            parser.error("Do not overwrite the solver state")
        np.savez_compressed(target, **result)

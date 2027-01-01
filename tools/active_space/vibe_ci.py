"""vibe-qc backend for full, selected and truncated CI."""

from bisect import bisect_left

import numpy as np
from embedding import Solution, check_space, spin_square, validate
from scipy import sparse
from scipy.sparse.linalg import LinearOperator, eigsh
from spin_complete import projected_operators
from vibeqc.solvers import (
    SelectedCIOptions,
    casci,
    cisd,
    generate_determinants,
    make_rdm12,
    selected_casci,
)


def physicists(eri):
    # CP2K supplies (pq|rs); the public vibe-qc interface takes <pr|qs>.
    return np.ascontiguousarray(eri.swapaxes(1, 2))


def densities(c, determinants, n, electrons):
    dm, gamma = make_rdm12(c, determinants, n, backend="cpp")
    s2 = electrons * (4 - electrons) / 4 - 0.5 * np.einsum("pqqp", gamma)
    return dm, gamma, s2


def prepare_sigma(eri, g, nelec):
    """Apply the active Hamiltonian in the full CAS determinant order."""
    from vibeqc import solvers

    n = len(eri)
    if hasattr(solvers, "casci_sigma"):
        ms2 = nelec[0] - nelec[1]
        return lambda c, h1: solvers.casci_sigma(c, h1, g, sum(nelec), n, ms2=ms2)

    # Older vibe-qc releases expose only the chemists' integral kernel.
    from vibeqc._vibeqc_core import casci_direct_sigma

    chem = np.ascontiguousarray(eri)
    return lambda c, h1: casci_direct_sigma(c, h1, chem, n, *nelec)


def prepare_casci(eri, nelec, args):
    n = len(eri)
    check_space(n, nelec)
    electrons = sum(nelec)
    g = physicists(eri)
    sigma = prepare_sigma(eri, g, nelec)

    def solve(h1):
        # The effective h1 already includes the inactive orbitals. CP2K
        # adds the inactive energy outside the active-space solver.
        ci = casci(
            h1,
            g,
            electrons,
            n,
            ms2=0,
            nroots=args.search_roots,
            backend="cpp",
            residual_tol=min(1e-11, args.residual_tol),
        )
        vectors = ci.ci_coeffs_all.T if args.search_roots > 1 else [ci.ci_coeffs]
        roots, spins, residuals = [], [], []
        for root, c in enumerate(vectors):
            dm, gamma, s2 = densities(c, ci.determinants, n, electrons)
            # M_s = 0 includes higher-spin states. Keep a fixed number of
            # singlets even when their positions in the spectrum change.
            if abs(s2) > args.spin_tol:
                print(f"Skipping root {root} with <S^2> = {s2:.8g}", flush=True)
                continue
            energy = ci.e_totals[root]
            residual = np.linalg.norm(sigma(c, h1) - energy * c)
            result = Solution(
                energy, dm, gamma, ci.n_det, s2, residual, (dm / 2, dm / 2)
            )
            validate(result, h1, eri, nelec, args, f"vibe-qc CASCI root {root}")
            if not roots:
                d, g2 = dm, gamma
            elif args.state_avg:
                d += dm
                g2 += gamma
            roots.append(root)
            spins.append(s2)
            residuals.append(residual)
            if len(roots) == args.nroots:
                break
        else:
            raise ValueError(
                "Too few states passed the singlet check. Increase --search-roots."
            )

        count = args.nroots if args.state_avg else 1
        d /= count
        g2 /= count
        energies = np.asarray(ci.e_totals)[roots]
        state = Solution(
            energies[:count].mean(),
            d,
            g2,
            ci.n_det,
            np.mean(spins[:count]),
            max(residuals[:count]),
            (d / 2, d / 2),
        )
        return state, {
            "root_indices": roots,
            "root_energies": energies,
            "root_spin_square": spins,
            "root_residuals": residuals,
            "averaged_roots": count,
        }

    return solve


def truncated_ci(h1, eri, nelec, *, target=None):
    """Solve CISD or select a variational CI space of the requested target size."""
    n = len(eri)
    check_space(n, nelec)
    inputs = (h1, physicists(eri), sum(nelec), n)
    if target is None:
        ci = cisd(*inputs, ms2=0)
    else:
        options = SelectedCIOptions(
            target_size=target,
            do_pt2_correction=False,
            conv_tol_energy=1e-10,
            pt2_threshold=1e-12,
            significant_coeff=0.0,
        )
        ci = selected_casci(*inputs, ms2=0, options=options)

    # Truncated lists are not in the direct kernel's full-CAS order.
    strings = (1 << np.asarray(ci.determinants, dtype=np.int64)).sum(axis=2)
    ham, _, _ = projected_operators(h1, eri, nelec[0], strings)
    c = ci.ci_coeffs
    residual = np.linalg.norm(ham @ c - ci.e_total * c)
    dm, gamma, s2 = densities(c, ci.determinants, n, sum(nelec))
    return Solution(ci.e_total, dm, gamma, ci.n_det, s2, residual, (dm / 2, dm / 2))


def spin_excitations(n, count):
    """Stack E_pq = a^+_p a_q on the strings of one spin in vibe-qc order."""
    index = {occ: i for i, (occ, _) in enumerate(generate_determinants(n, count, 0))}
    size = len(index)
    rows, cols, signs = [], [], []
    for occ, j in index.items():
        for k, q in enumerate(occ):
            rest = occ[:k] + occ[k + 1 :]
            for p in range(n):
                if p in rest:
                    continue
                pos = bisect_left(rest, p)
                i = index[rest[:pos] + (p,) + rest[pos:]]
                rows.append((p * n + q) * size + i)
                cols.append(j)
                signs.append((-1) ** (k + pos))
    return sparse.csr_matrix((signs, (rows, cols)), shape=(n * n * size, size))


def spin_densities(c, alpha, beta, n):
    """Form spin blocks from E_pq |CI> without doubling the orbital space."""
    x = c.reshape(alpha.shape[1], beta.shape[1])
    a = (alpha @ x).reshape(n, n, -1)
    b = (beta @ x.T).reshape(n, n, *x.T.shape).swapaxes(2, 3).reshape(n, n, -1)
    dm = np.stack((a @ c, b @ c))

    def pair(left, right):
        return np.einsum("qpi,rsi->pqrs", left, right, optimize=True)

    # E_pq E_rs includes delta_qr E_ps for equal spins.
    aa = pair(a, a) - np.einsum("qr,ps->pqrs", np.eye(n), dm[0])
    bb = pair(b, b) - np.einsum("qr,ps->pqrs", np.eye(n), dm[1])
    return dm, np.stack((aa, pair(a, b), bb))


def prepare_spin_casci(eri, nelec, args, sab):
    """Solve the two-channel problem at the spin projection set by CP2K."""
    n = eri.shape[-1]
    if n > 31:
        raise ValueError("The direct vibe-qc kernel supports at most 31 orbitals")
    sigma = prepare_sigma(eri[0], physicists(eri[0]), nelec)
    alpha, beta = (spin_excitations(n, count) for count in nelec)
    na, nb = alpha.shape[1], beta.shape[1]
    size = na * nb

    # The direct kernel applies h_alpha and (aa|aa) to both spins. Restore
    # the differences from the other CP2K blocks without assuming that
    # the mixed block is symmetric under exchange of the two orbital pairs.
    ab = (eri[1] - eri[0]).reshape(n * n, n * n)
    bb = 0.5 * (eri[2] - eri[0])
    # Normal order the beta-beta product E_pq E_rs as in spin_densities.
    shift = np.einsum("pqqs->ps", bb)
    bb = bb.reshape(n * n, n * n)
    separate = ab.any() or bb.any()

    def roots(h1):
        delta = (h1[1] - h1[0] - shift).ravel()
        one_beta = sparse.kron(delta, sparse.eye(nb), format="csr") @ beta

        def apply(c):
            c = c.ravel()
            x = c.reshape(na, nb)
            correction = (one_beta @ x.T).T
            if separate:
                # The supermatrices are symmetric within each real orbital
                # pair, so the left generator can act through its transpose.
                b = (beta @ x.T).reshape(n * n, -1)
                same = (bb @ b).reshape(n * n * nb, na)
                correction += (beta.T @ same).T
                mixed = (ab @ b).reshape(n * n, nb, na).swapaxes(1, 2)
                correction += alpha.T @ mixed.reshape(n * n * na, nb)
            return sigma(c, h1[0]) + correction.ravel()

        op = LinearOperator((size, size), matvec=apply, dtype=float)
        if size <= 2 * args.nroots + 1:
            # The Lanczos basis would span the full space.
            _, vectors = np.linalg.eigh(op @ np.eye(size))
            vectors = vectors[:, : args.nroots]
        else:
            start = np.random.default_rng(0).standard_normal(size)
            if not (op @ start).any():
                # Even nonzero integrals can give H = 0 in a polarized
                # sector. Shift only the Lanczos operator so ARPACK can start.
                op = LinearOperator(
                    (size, size), matvec=lambda c: apply(c) + c.ravel(), dtype=float
                )
            _, vectors = eigsh(op, k=args.nroots, which="SA", tol=1e-13, v0=start)
        for c in vectors.T:
            hc = apply(c)
            energy = c @ hc
            residual = np.linalg.norm(hc - energy * c)
            d, g = spin_densities(c, alpha, beta, n)
            yield energy, d, g, spin_square(g[1], nelec, sab), residual

    return roots

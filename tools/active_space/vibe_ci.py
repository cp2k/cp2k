"""vibe-qc backend for restricted full, selected and truncated CI."""

import numpy as np
from embedding import Solution, check_space, validate
from spin_complete import projected_operators
from vibeqc.solvers import SelectedCIOptions, casci, cisd, make_rdm12, selected_casci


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

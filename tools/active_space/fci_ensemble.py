"""Zero-temperature ensemble embedding in a real, fixed-particle space."""

from math import comb

import numpy as np
from embedding import Solution, Trial, check_unrestricted, unrestricted_state, validate
from scipy import sparse
from scipy.linalg import eigh, null_space
from scipy.optimize import BFGS
from scipy.sparse.linalg import LinearOperator, cg, eigsh


def maximum(x):
    return np.max(np.abs(x))


def project(matrix, count, ceiling):
    """Project onto matrices with the required trace and bounded occupations."""
    values, vectors = np.linalg.eigh((matrix + matrix.T) / 2)
    lo, hi = -values[-1], ceiling - values[0]
    for _ in range(60):
        shift = (lo + hi) / 2
        if np.clip(values + shift, 0, ceiling).sum() < count:
            lo = shift
        else:
            hi = shift
    return (vectors * np.clip(values + shift, 0, ceiling)) @ vectors.T


def spin_basis(n, nelec):
    """Orthonormal kernel of S+ in PySCF determinant order (S = M_s)."""
    from pyscf.fci import cistring

    # S+ preserves the double and single occupations. Raising a beta spin
    # crosses one fermion per preceding single and two per preceding pair.
    alpha, beta = (cistring.make_strings(range(n), k) for k in nelec)
    groups = {}
    for i, a in enumerate(alpha):
        for j, b in enumerate(beta):
            groups.setdefault((a & b, a ^ b), []).append(i * len(beta) + j)
    rows, cols, data = [], [], []
    offset = 0
    for (_, single), group in groups.items():
        keys = {}
        entries = []
        for j, index in enumerate(group):
            b = int(beta[index % len(beta)])
            down = b & int(single)
            while down:
                bit = down & -down
                row = keys.setdefault(b ^ bit, len(keys))
                sign = (-1) ** (int(single) & (bit - 1)).bit_count()
                entries.append((row, j, sign))
                down ^= bit
        raising = np.zeros((len(keys), len(group)))
        for i, j, sign in entries:
            raising[i, j] = sign
        block = null_space(raising)
        i, j = np.nonzero(block)
        rows.extend(np.asarray(group)[i])
        cols.extend(offset + j)
        data.extend(block[i, j])
        offset += block.shape[1]
    # Remove the higher spin states also present at M_s + 1.
    na, nb = nelec
    size = len(alpha) * len(beta)
    if nb and offset != size - comb(n, na + 1) * comb(n, nb - 1):
        raise ValueError("Inconsistent spin-projected dimension")
    return sparse.csr_matrix((data, (rows, cols)), shape=(size, offset))


class PySCFSpace:
    """Projected Hamiltonian, one-body perturbations and physical RDMs."""

    def __init__(self, eri, nelec, args, sab, roks):
        from pyscf.fci import direct_spin1, direct_uhf

        if roks and (sab is None or nelec[0] <= nelec[1]):
            raise ValueError("Expected high-spin ROKS")
        self.eri, self.nelec, self.args, self.sab = eri, nelec, args, sab
        self.n = n = eri.shape[-1]
        self.shape = tuple(comb(n, k) for k in nelec)
        self.size = self.shape[0] * self.shape[1]
        self.counts = nelec if args.uhf else (sum(nelec),)
        self.solver = direct_uhf.FCI() if args.uhf else direct_spin1.FCI()
        self.q = (
            spin_basis(n, nelec)
            if roks or not args.uhf
            else sparse.eye(self.size, format="csr")
        )

    def matrix(self, h):
        """Use PySCF's small-space diagonalization size, then switch to direct CI."""
        q, n, ne = self.q, self.n, self.nelec
        if self.size <= self.solver.pspace_size:
            order, matrix = self.solver.pspace(h, self.eri, n, ne, np=self.size)
            basis = q[order]
            return basis.T @ matrix @ basis

        effective = self.solver.absorb_h1e(h, self.eri, n, ne, 0.5)

        def apply(x):
            ci = (q @ x).reshape(self.shape)
            return q.T @ self.solver.contract_2e(effective, ci, n, ne).ravel()

        return LinearOperator((q.shape[1],) * 2, matvec=apply, dtype=float)

    def actions(self, fields, low):
        """Apply each one-body perturbation to the current ground manifold."""
        ci = (self.q @ low).T.reshape(-1, *self.shape)
        return np.array(
            [
                [
                    self.q.T @ self.solver.contract_1e(f, c, self.n, self.nelec).ravel()
                    for c in ci
                ]
                for f in fields
            ]
        )

    def density(self, vector):
        ci = (self.q @ vector).reshape(self.shape)
        if self.args.uhf:
            return np.asarray(self.solver.make_rdm1s(ci, self.n, self.nelec))
        return self.solver.make_rdm1(ci, self.n, self.nelec)

    def result(self, h, energy, vectors, weights, residual):
        """Reconstruct the physical 1- and 2-RDM in the statistical eigenbasis."""
        n, ne, solver = self.n, self.nelec, self.solver
        density = gamma = spin = 0.0
        for weight, vector in zip(weights, vectors.T, strict=True):
            ci = (self.q @ vector).reshape(self.shape)
            if self.args.uhf:
                d, g, s2 = unrestricted_state(solver, ci, n, ne, self.sab)
            else:
                d, g = solver.make_rdm12(ci, n, ne)
                s2 = solver.spin_square(ci, n, ne)[0]
            density += weight * d
            gamma += weight * g
            spin += weight * s2
        blocks = tuple(density) if self.args.uhf else (density / 2, density / 2)
        result = Solution(energy, density, gamma, self.size, spin, residual, blocks)
        if self.args.uhf:
            check_unrestricted(result, h, self.eri, ne, self.args)
        else:
            validate(result, h, self.eri, ne, self.args, "FCI ensemble")
        extra = {"overlap_ab": self.sab} if self.args.uhf else {}
        return result, extra


def lowest(matrix, gap=None):
    """Find one state for a subgradient or the entire lowest energy cluster."""
    n = matrix.shape[0]
    if isinstance(matrix, np.ndarray):
        e, u = eigh(matrix, subset_by_index=(0, 0) if gap is None else None)
    else:
        count = 1 if gap is None else 2
        while count < n:
            e, u = eigsh(
                matrix,
                k=count,
                which="SA",
                tol=1e-13,
                v0=np.random.default_rng(42).standard_normal(n),
            )
            if gap is None or e[-1] - e[0] > gap:
                break
            count *= 2
        else:
            # Resolving the whole sector already requires a complete basis.
            e, u = eigh(matrix @ np.eye(n))
    m = 1 if gap is None else np.count_nonzero(e - e[0] <= gap)
    return e[:m], u[:, :m]


def response(matrix, e, low, actions, weights):
    """Solve the first-order CI equations outside the whole ground manifold."""
    result = np.zeros((len(actions), len(actions)))
    for i, energy in enumerate(e):
        rhs = actions[:, i].T.copy()
        rhs -= low @ (low.T @ rhs)

        def apply(x, energy=energy):
            return matrix @ x - energy * x + low @ (low.T @ x)

        if isinstance(matrix, np.ndarray):
            delta = np.linalg.solve(
                matrix - energy * np.eye(len(matrix)) + low @ low.T, rhs
            )
        else:
            operator = LinearOperator(matrix.shape, matvec=apply, dtype=float)
            delta = np.empty_like(rhs)
            for j, b in enumerate(rhs.T):
                delta[:, j], status = cg(operator, b, atol=1e-13, rtol=1e-11)
                if status:
                    raise ValueError("FCI ensemble response did not converge")
        result -= 2 * np.einsum("a,jan->jn", weights[:, i], actions) @ delta
    return result


def minimize_dual(objective, size):
    """Use Armijo backtracking since a level crossing can violate Wolfe curvature."""
    inverse = BFGS(init_scale=1.0)
    inverse.initialize(size, "inv_hess")
    x = np.zeros(size)
    value, gradient = objective(x)
    for _ in range(100):
        if maximum(gradient) < 1e-10:
            break
        step = -inverse.dot(gradient)
        while maximum(step) > 1e-15:
            trial, new_gradient = objective(x + step)
            if trial <= value + 1e-4 * (gradient @ step):
                break
            step *= 0.5
        else:
            break
        if not np.array_equal(new_gradient, gradient):
            inverse.update(step, new_gradient - gradient)
        x += step
        value, gradient = trial, new_gradient
    return x


class Ensemble:
    """Track a statistical matrix between CP2K fields within one socket session."""

    def __init__(self, space, gap, eps_e, eps_p):
        self.space, self.gap = space, gap
        self.eps_e, self.eps_p = eps_e, eps_p
        self.last = self.previous = self.prediction = None

        # Scalar potentials shift the energy but leave each spin population
        # unchanged. Work in orthonormal traceless coordinates for each block.
        n = space.n
        self.counts = space.counts
        self.ceiling = 2 / len(self.counts)
        unit = np.eye(n)
        self.uniform = np.array([unit * k / n for k in self.counts])
        basis = [np.diag(d) for d in null_space(np.ones((1, n))).T]
        for i, j in zip(*np.tril_indices(n, -1), strict=True):
            op = np.outer(unit[i], unit[j])
            basis.append((op + op.T) / np.sqrt(2))
        self.flat = np.kron(np.eye(len(self.counts)), np.reshape(basis, (-1, n * n)))
        if len(self.counts) == 1:
            self.uniform = self.uniform[0]
        self.fields = self.flat.reshape(-1, *self.uniform.shape)
        self.kernel = 0.035 * np.eye(len(self.flat))

    def unpack(self, x):
        return (x @ self.flat).reshape(self.uniform.shape)

    def bounded(self, density):
        blocks = density.reshape(len(self.counts), self.space.n, self.space.n)
        return np.array(
            [
                project(p, k, self.ceiling)
                for p, k in zip(blocks, self.counts, strict=True)
            ]
        ).reshape(density.shape)

    def observe(self, p, h):
        # Positive-curvature BFGS secants approximate the CP2K response dh/dP.
        # Small density changes can still split a nearly degenerate level
        # by more than EPS_FCI_GAP after the density tolerance is met.
        if self.last is not None:
            x, y = p - self.last[0], h - self.last[1]
            if x @ y > 1e-4 * (x @ x) and np.linalg.norm(x) > 1e-12:
                kx = self.kernel @ x
                self.kernel += np.outer(y, y) / (x @ y) - np.outer(kx, kx) / (x @ kx)
        self.last = p, h

    def correct(self, x, matrix, e, low):
        """Enforce self-consistency and a scalar Hamiltonian on the lowest subspace."""
        actions = self.space.actions(self.fields, low)
        blocks = actions @ low
        m = len(e)
        center = np.trace(blocks, axis1=1, axis2=2) / m
        # Discard changes of statistical matrix invisible to the one-body density.
        mapping = (blocks - center[:, None, None] * np.eye(m)).reshape(len(x), -1)
        u, s, vt = np.linalg.svd(mapping, full_matrices=False)
        use = s > 1e-11 * max(1.0, s[0])
        b = u[:, use]
        v = vt[use] / s[use, None]
        delta = (v.T @ (b.T @ (x - center))).reshape(m, m)
        w = project(np.eye(m) / m + delta, 1, 1)
        error = np.einsum("iab,ba->i", blocks, w) - x
        constraints = -v @ np.diag(e - e[0]).ravel()
        chi = response(matrix, e, low, actions, w)
        lhs = np.block(
            [
                [np.eye(len(x)) - chi @ self.kernel, -b],
                [b.T @ self.kernel, np.zeros((len(v), len(v)))],
            ]
        )
        dx = np.linalg.solve(lhs, np.r_[error, constraints])[: len(x)]
        return dx, w, maximum(error)

    def predict(self, p, h):
        # Minimize the convex dual of the local model h(P') = h + K(P'-P).
        # A single lowest state supplies a subgradient even at a crossing.
        factor = np.linalg.cholesky(self.kernel)

        def objective(x):
            shift = factor @ x
            e, u = lowest(self.space.matrix(self.unpack(h + shift)))
            q = self.flat @ self.space.density(u[:, 0]).ravel()
            return 0.5 * (x @ x) + p @ shift - e[0], x + factor.T @ (p - q)

        seed = minimize_dual(objective, len(p))
        trial = self.bounded(
            self.uniform + self.unpack(p + np.linalg.solve(factor.T, seed))
        )
        x = self.flat @ trial.ravel()
        self.prediction = None
        for _ in range(12):
            matrix = self.space.matrix(self.unpack(h + self.kernel @ (x - p)))
            # Near a fixed point the dual minimum can be flat to roundoff.
            # Include unresolved levels in the Newton model only. The next
            # CP2K field must still pass the original gap test.
            gap = self.gap
            if maximum(x - p) < self.eps_p:
                gap = max(gap, np.sqrt(np.finfo(float).eps) * max(1.0, maximum(h)))
            e, low = lowest(matrix, gap)
            dx, w, error = self.correct(x, matrix, e, low)
            if maximum(dx) < 1e-13:
                if error < 1e-7:
                    self.prediction = low, w
                    return self.uniform + self.unpack(x)
                break
            if maximum(dx) > 0.1:
                break
            x += dx
        return trial

    def transport(self, low):
        """Rotate the prediction into the measured basis without refitting it."""
        if low.shape[1] == 1:
            return np.ones(1), np.eye(1)
        if self.prediction is not None:
            basis, w = self.prediction
            if low.shape == basis.shape:
                left, overlap, right = np.linalg.svd(low.T @ basis)
                if min(overlap) >= 0.99999:
                    weights, rotation = np.linalg.eigh(w)
                    weights = np.maximum(weights, 0)
                    return weights / weights.sum(), left @ right @ rotation
        return None

    def __call__(self, h1, pin, inactive):
        if not np.isfinite(pin).all() or maximum(self.bounded(pin) - pin) > 1e-8:
            raise ValueError("Invalid input ensemble density")
        h, p = self.flat @ h1.ravel(), self.flat @ pin.ravel()
        self.observe(p, h)
        matrix = self.space.matrix(self.unpack(h))
        e, low = lowest(matrix, self.gap)
        shift = np.sum(self.uniform * h1)
        energy = e[0] + shift
        measured = self.transport(low)
        if measured is not None:
            weights, rotation = measured
            energy = weights @ ((rotation**2).T @ e) + shift
            vectors = low @ rotation
            raw = sum(
                w * self.space.density(c)
                for w, c in zip(weights, vectors.T, strict=True)
            )
            if maximum(raw - pin) <= self.eps_p:
                if (
                    self.previous is not None
                    and abs(energy + inactive - self.previous) <= self.eps_e
                ):
                    residual = max(
                        np.linalg.norm(matrix @ v - a * v)
                        for a, v in zip(e, low.T, strict=True)
                    )
                    result, extra = self.space.result(
                        h1, energy, vectors, weights, residual
                    )
                    extra.update(
                        ensemble_weights=weights,
                        ensemble_width=e[-1] - e[0],
                        root_energies=e + shift,
                    )
                    return result, extra
                # Only the energy test is outstanding. Keep the same field.
                self.previous = energy + inactive
                return Trial(energy, pin), {}

        self.previous = energy + inactive
        # Even a vanishing step must be returned as a trial. CP2K requests
        # another field until we have independently verified the prediction.
        return Trial(energy, self.predict(p, h)), {}

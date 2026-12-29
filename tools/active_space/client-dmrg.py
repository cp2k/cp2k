#!/usr/bin/env python3
"""Ground-state DMRG with block2 in the active orbitals supplied by CP2K."""

import argparse
import json
from contextlib import contextmanager
from importlib.metadata import version
from math import comb
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import numpy as np
from embedding import (
    Solution,
    check_positive,
    check_unrestricted,
    connect,
    socket_options,
    validate,
)


def save_mps(snapshot, path, sector):
    """Replace the checkpoint only after all state and density checks pass."""
    with TemporaryDirectory(dir=path.parent) as tmp:
        target = Path(tmp) / "checkpoint"
        with ZipFile(target, "w") as archive:
            files = sorted(file.name for file in snapshot.iterdir())
            archive.writestr("state.json", json.dumps(dict(sector=sector, files=files)))
            for name in files:
                archive.write(snapshot / name, name)
        target.replace(path)


def restore_mps(folder, path, sector):
    with ZipFile(path) as archive:
        state = json.loads(archive.read("state.json"))
        if state["sector"] != sector:
            raise ValueError("Incompatible block2 version, symmetry or active space")
        files = state["files"]
        if (
            not files
            or "CP2K-mps_info.bin" not in files
            or "F.MPS.CP2K.-1" not in files
        ):
            raise ValueError("Incomplete MPS checkpoint")
        for name in files:
            if name != Path(name).name or name in (".", ".."):
                raise ValueError("Invalid MPS checkpoint entry")
            # Verify each ZIP member's checksum before block2 reads the data.
            archive.extract(name, folder)


def spin_densities(driver, ket, norm=1.0):
    # block2 stores <p+ r+ s q>. CP2K uses the chemists' order p,q,r,s.
    d = np.asarray(driver.get_1pdm(ket)) / norm
    g = np.asarray(driver.get_2pdm(ket)).transpose(0, 1, 4, 2, 3) / norm
    return d, g


def check_contractions(d, g, nelec):
    na, nb = nelec
    for block, spin, count in (
        (g[0], d[0], na - 1),
        (g[1], d[0], nb),
        (g[1].transpose(2, 3, 0, 1), d[1], na),
        (g[2], d[1], nb - 1),
    ):
        if not np.allclose(
            np.einsum("pqrr->pq", block), count * spin, atol=1e-8, rtol=0
        ):
            raise ValueError("Inconsistent DMRG spin density matrices")


def optimize(driver, mpo, restart, args):
    if restart:
        ket = driver.load_mps("CP2K")
        ket, _ = driver.adjust_mps(ket, dot=2)
    else:
        ket = driver.get_random_mps(tag="CP2K", bond_dim=args.bond_dimension)
    # End with two noise-free one-site sweeps. Compare their
    # energies and monitor truncation on the last two-site sweep.
    energy = driver.dmrg(
        mpo,
        ket,
        n_sweeps=args.sweeps,
        bond_dims=[args.bond_dimension],
        noises=[1e-5, 1e-6, 0],
        thrds=[1e-16],
        tol=0.0,
        twosite_to_onesite=args.sweeps - 2,
    )
    _, weights, energies = driver.get_dmrg_results()
    drift = abs(energies[-1, 0] - energies[-2, 0])
    discarded = weights[-3]
    if not np.isfinite(drift) or drift > args.energy_tol:
        raise ValueError(f"DMRG sweep energy change {drift:.3g} Ha exceeds tolerance")
    if not np.isfinite(discarded) or (
        args.max_discarded_weight is not None and discarded > args.max_discarded_weight
    ):
        raise ValueError(f"DMRG discarded weight {discarded:.3g} exceeds tolerance")
    driver.align_mps_center(ket, 0)
    return ket, energy, energies[:, 0], drift, discarded


def prepare(eri, nelec, args, sab=None):
    from pyblock2.driver.core import DMRGDriver, SymmetryTypes

    n = eri.shape[-1]
    if n < 3:
        raise ValueError("block2 density evaluation requires at least three orbitals")
    su2 = args.symmetry == "su2" or not args.uhf
    if (
        su2
        and args.uhf
        and (
            not np.allclose(sab, np.eye(n), atol=1e-9, rtol=0)
            or not np.array_equal(eri[0], eri[1])
            or not np.array_equal(eri[0], eri[2])
        )
    ):
        raise ValueError(
            "SU(2) requires common orbitals and spin-independent integrals"
        )
    ms2 = nelec[0] - nelec[1]
    size = comb(n, nelec[0]) * comb(n, nelec[1])
    symmetry = "SU2" if su2 else "SZ"
    sector = [version("block2"), symmetry, n, *nelec]
    restart = args.restart

    @contextmanager
    def system(folder, mode):
        driver = DMRGDriver(scratch=str(folder), n_threads=args.threads, symm_type=mode)
        try:
            driver.initialize_system(n_sites=n, n_elec=sum(nelec), spin=ms2)
            yield driver
        finally:
            driver.finalize()

    def solve(h1):
        nonlocal restart
        # The MPO constructor can modify its input arrays.
        if su2 and args.uhf:
            if not np.allclose(h1[0], h1[1], atol=1e-12, rtol=0):
                raise ValueError("Spin-dependent embedding potentials require SZ")
            one, two = h1[0].copy(), eri[0].copy()
        elif su2:
            one, two = h1.copy(), eri.copy()
        else:
            one, two = tuple(h1.copy()), tuple(eri.copy())
        with TemporaryDirectory(dir=".") as scratch:
            folder = Path(scratch)
            if restart:
                restore_mps(folder, restart, sector)
            with system(folder, SymmetryTypes[symmetry]) as driver:
                mpo = driver.get_qc_mpo(one, two, iprint=0)
                del one, two
                ket, energy, energies, drift, discarded = optimize(
                    driver, mpo, restart, args
                )
                if not args.uhf:
                    d = driver.get_1pdm(ket).copy()
                    g = driver.get_2pdm(ket).transpose(0, 3, 1, 2).copy()
                elif su2:
                    # Select M_s=S from the singlet embedding. The component
                    # has norm squared 1/(2S+1) before normalization.
                    driver.mps_change_to_sz(ket, "SPIN", sz=ms2)
                else:
                    d, g = spin_densities(driver, ket)
                if args.checkpoint:
                    # Preserve the variational MPS, not the projected copy.
                    snapshot = folder / "snapshot"
                    snapshot.mkdir()
                    ket.info.save_data(str(snapshot / "CP2K-mps_info.bin"))
                    ket.info.copy_mutable(str(snapshot))
                    ket.copy_data(str(snapshot))
            if args.uhf and su2:
                with system(folder, SymmetryTypes.SZ) as driver:
                    spin = driver.load_mps("SPIN")
                    norm = driver.expectation(spin, driver.get_identity_mpo(), spin)
                    if not np.isclose(norm * (ms2 + 1), 1.0, atol=1e-8, rtol=0):
                        raise ValueError("Invalid norm of the spin-projected MPS")
                    d, g = spin_densities(driver, spin, norm)

            extra = dict(
                symmetry=symmetry,
                bond_dimension=args.bond_dimension,
                sweep_energies=energies,
                discarded_weight=discarded,
                residual_kind="sweep_energy_change",
                restarted=bool(restart),
            )
            if args.uhf:
                check_contractions(d, g, nelec)
                exchange = np.einsum("pqrs,ps,qr", g[1], sab, sab, optimize=True)
                s2 = (ms2 / 2) ** 2 + sum(nelec) / 2 - exchange
                state = Solution(energy, d, g, size, s2, drift, tuple(d))
                check_unrestricted(state, h1, eri, nelec, args)
                extra["overlap_ab"] = sab
            else:
                electrons = sum(nelec)
                s2 = electrons * (4 - electrons) / 4 - 0.5 * np.einsum("pqqp", g)
                state = Solution(energy, d, g, size, s2, drift, (d / 2, d / 2))
                validate(state, h1, eri, nelec, args, "DMRG")
            if su2 and abs(s2 - ms2 * (ms2 + 2) / 4) > args.spin_tol:
                raise ValueError("Unexpected total spin for spin-adapted DMRG")
            print(
                f"DMRG {symmetry}: {energy:.14f} Ha, <S^2> {s2:.8g}, "
                f"sweep change {drift:.3g} Ha, discarded weight {discarded:.3g}",
                flush=True,
            )
            if args.checkpoint:
                save_mps(snapshot, args.checkpoint, sector)
                restart = args.checkpoint
            return state, extra

    return solve


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    socket_options(parser, bitstrings=False)
    parser.set_defaults(residual_tol=None)
    parser.add_argument("--backend", choices=("block2",), default="block2")
    parser.add_argument(
        "--uhf", action="store_true", help="Receive two CP2K spin channels"
    )
    parser.add_argument("--symmetry", choices=("auto", "su2", "sz"), default="auto")
    parser.add_argument("--bond-dimension", type=int, default=128)
    parser.add_argument("--sweeps", type=int, default=16)
    parser.add_argument(
        "--energy-tol",
        type=float,
        default=1e-8,
        help="Maximum final sweep energy change in hartree",
    )
    parser.add_argument("--max-discarded-weight", type=float)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument(
        "--checkpoint",
        type=Path,
        help="Save the converged MPS and reuse it for the next potential",
    )
    parser.add_argument(
        "--restart", type=Path, help="Start from a trusted MPS checkpoint"
    )
    args = parser.parse_args(argv)
    check_positive(parser, args, "threads", "energy_tol", "max_discarded_weight")
    if args.bond_dimension < 2 or args.sweeps < 4:
        parser.error("Use a bond dimension of at least two and at least four sweeps")
    if args.max_discarded_weight is not None and args.max_discarded_weight > 1:
        parser.error("Discarded weight cannot exceed one")
    if not args.uhf and args.symmetry == "sz":
        parser.error("SZ requires --uhf")
    if args.uhf and args.spin_analysis:
        parser.error("Local spins require restricted singlets")
    if args.restart and not args.restart.is_file():
        parser.error("MPS checkpoint not found")
    if (
        args.checkpoint
        and args.checkpoint.exists()
        and (not args.restart or not args.checkpoint.samefile(args.restart))
    ):
        parser.error("Checkpoint exists. Use --restart or choose another output file")
    if args.output and any(
        p and p.resolve() == args.output.resolve()
        for p in (args.restart, args.checkpoint)
    ):
        parser.error("Use different files for the MPS and the density matrices")
    return args


if __name__ == "__main__":
    connect(parse_args(), prepare)

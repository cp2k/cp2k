#!/usr/bin/env python3

# author: BSG

import numpy as np
import argparse


def parse_args():
    parser = argparse.ArgumentParser(description="Run RIXS convolution script.")
    parser.add_argument(
        "--filename", type=str, help="Input data file from cp2k (*.rixs)"
    )
    parser.add_argument("--v_states", type=int, help="Number of valence excited states")
    parser.add_argument(
        "--gamma_core",
        "--gamma",
        type=float,
        default=0.075,
        help="Core-hole lifetime broadening (half-width) along w_in in eV",
    )
    parser.add_argument(
        "--kappa", type=float, default=60.0, help="Scattering angle in degrees"
    )
    parser.add_argument(
        "--gamma_emit",
        type=float,
        default=None,
        help="Broadening (half-width) along w_out in eV, e.g. the experimental "
        "resolution (default: same as --gamma_core)",
    )
    parser.add_argument(
        "--e_range",
        type=float,
        nargs=2,
        default=[-0.5, 5.0],
        metavar=("E_MIN", "E_MAX"),
        help="Incident window relative to the lowest core excitation in eV "
        "(default: -0.5 5.0)",
    )
    parser.add_argument(
        "--n_points", type=int, default=500, help="Number of incident energy points"
    )
    parser.add_argument(
        "--n_out",
        type=int,
        default=None,
        help="Number of w_out points (default: spacing of gamma_emit / 4)",
    )
    return parser.parse_args()


# hbar = 6.6260689 * 10**-34 / (2 * np.pi)
hbar = 1  # a.u.

dirs = ["x", "y", "z"]
ndirs = len(dirs)


def get_sigma_tensor_elastic(mu_0i):
    """
    Calculate elastic cross-section tensor for each core-excited state i:
    sigma_{alpha beta gamma delta}^{i,0}

    Parameters:
    - mu_0i: array (c_states, 3) dipole moments (i->0)

    Returns:
    - sigma: array (c_states,3,3,3,3) tensor
    """
    return np.einsum("ia,ib,ic,id->iabcd", mu_0i, mu_0i, mu_0i, mu_0i)


def get_sigma_tensor(f_state, mu_0i, mu_if):
    """
    Calculate absorption cross-section tensor of final valence state f
    for each core-excited state i: sigma_{alpha beta gamma delta}^{i,f}

    Parameters:
    - f_state: int, index of the final valence state
    - mu_0i: array (c_states, 3) dipole moments (i->0)
    - mu_if: array (c_states, v_states, 3) dipole moments (i->f)

    Returns:
    - sigma: array (c_states,3,3,3,3) tensor
    """
    mu_f = mu_if[:, f_state, :]
    return np.einsum("ia,ib,ic,id->iabcd", mu_f, mu_f, mu_0i, mu_0i)


def parse_spectrum_file(filename, v_states):
    """
    Parameters:
    - filename: str, path to the spectrum file
    - v_states: int, number of valence excited states
    """

    w_0i = []
    mu_0i = []
    w_if = []
    mu_if = []
    w_f0 = []

    with open(filename, "r") as f:
        lines = f.readlines()

    in_core_block = False
    in_valence_block = False

    count = 0

    for line in lines:
        line = line.strip()

        if "Excitation from ground-state" in line:
            in_core_block = True
            in_valence_block = False
            continue
        elif "Emission from core-excited state" in line:
            in_core_block = False
            in_valence_block = True
            continue
        elif line.startswith("=") or line.startswith("w_0i") or not line:
            continue

        tokens = line.split()

        if in_core_block and len(tokens) >= 5:
            e0i, mu_x, mu_y, mu_z = map(float, tokens[0:4])
            w_0i.append(e0i / hbar)
            mu_0i.append([mu_x, mu_y, mu_z])

        elif in_valence_block and len(tokens) >= 6:
            count += 1
            ei, ef = map(float, tokens[0:2])
            mu_x, mu_y, mu_z = map(float, tokens[2:5])
            mu_if.append((mu_x, mu_y, mu_z))
            w_if.append((ef - ei) / hbar)
            if count <= v_states:
                w_f0.append(ef / hbar)

    xas_w_0i = np.array(w_0i)
    xas_mu_0i = np.array(mu_0i)
    rixs_w_if = np.array(w_if)
    tddft_w_f0 = np.array(w_f0)
    c_states = len(mu_0i)

    # sanity check
    expected_total = c_states * v_states
    if len(mu_if) != expected_total:
        raise ValueError(
            f"Expected {expected_total} spectrum lines, but found {len(mu_if)}"
        )

    rixs_mu_if = np.zeros((c_states, v_states, 3))

    for idx, (mx, my, mz) in enumerate(mu_if):
        i = idx // v_states
        f = idx % v_states
        if i < c_states and f < v_states:
            rixs_mu_if[i, f] = [mx, my, mz]

    return xas_w_0i, xas_mu_0i, rixs_w_if, rixs_mu_if, tddft_w_f0


def convolve_sigma_averaged_tensor(
    mu_0i,
    mu_if,
    v_states,
    w_f0,
    w_0i,
    w_in_window,
    kappa_rad,
    Gamma_core,
    Gamma_emit=None,
    n_out=None,
):
    """
    Compute the RIXS spectrum with custom broadening on a (w_in, w_out) grid.
    The elastic peak appears at w_out = w_in, inelastic peaks at
    w_out = w_in - w_f0[f], i.e. as diagonals parallel to the elastic one.

    Parameters:
    - mu_0i: (c_states, 3) dipole moments (i->0)
    - mu_if: (c_states, v_states, 3) dipole moments (i->f)
    - v_states: int, number of valence excited states
    - w_f0: (v_states,) energy loss values (valence excitation energies)
    - w_0i: (c_states,) core excitation energies
    - w_in_window: (N,) array of incident photon energies
    - kappa_rad: float, scattering angle in radians
    - Gamma_core: float, core-hole lifetime broadening (half-width) along w_in
    - Gamma_emit: float, broadening (half-width) along w_out (default: Gamma_core)
    - n_out: int, number of w_out points (default: spacing of Gamma_emit / 4)

    Returns:
    - 2D array representing the RIXS spectrum, shape (N, n_out)
    - w_out_window: (n_out,) outgoing photon energies
    """
    ndirs = 3
    A = 3 + np.cos(kappa_rad) ** 2
    B = 0.5 * (1 - 3 * np.cos(kappa_rad) ** 2)

    if Gamma_emit is None:
        Gamma_emit = Gamma_core

    e_loss = np.concatenate(([0.0], w_f0))  # f = 0 is the elastic channel

    w_out_min = w_in_window[0] - np.max(w_f0) - 1.0
    w_out_max = w_in_window[-1] + 1.0
    if n_out is None:
        n_out = int(np.ceil((w_out_max - w_out_min) / (Gamma_emit / 4.0))) + 1
    w_out_window = np.linspace(w_out_min, w_out_max, n_out)
    N_incident = len(w_in_window)
    N_loss = len(w_out_window)
    spectrum = np.zeros((N_incident, N_loss))

    W_IN, W_OUT = np.meshgrid(w_in_window, w_out_window, indexing="ij")

    # resonance factor of each core state along w_in, shape (N, c_states)
    resonance = 1.0 / ((w_in_window[:, None] - w_0i[None, :]) ** 2 + Gamma_core**2)

    for f in range(v_states + 1):
        if f == 0:  # elastic
            sigma = get_sigma_tensor_elastic(mu_0i)
        else:  # inelastic
            sigma = get_sigma_tensor(f - 1, mu_0i, mu_if)
        prefac = w_in_window**2 * (w_in_window - e_loss[f]) ** 2

        Omega = W_OUT + e_loss[f] - W_IN
        Delta = Gamma_emit / np.pi / (Omega**2 + Gamma_emit**2)

        val = 0.0
        for alpha in range(ndirs):
            for beta in range(ndirs):
                val += A * sigma[:, alpha, alpha, beta, beta]
                val += B * (
                    sigma[:, alpha, beta, alpha, beta]
                    + sigma[:, alpha, beta, beta, alpha]
                )
        val = resonance @ val  # sum over core states, shape (N,)

        spectrum += (prefac * val)[:, None] * Delta / 30.0

    return spectrum / np.max(spectrum), w_out_window


if __name__ == "__main__":
    args = parse_args()
    filename = args.filename
    v_states = args.v_states
    kappa_deg = args.kappa
    kappa_rad = np.radians(kappa_deg)
    Gamma_core = args.gamma_core

    molecule = filename.split(".")[0]

    w_0i, mu_0i, w_if, mu_if, w_f0 = parse_spectrum_file(filename, v_states)
    print(np.shape(w_if), np.shape(mu_if), np.shape(w_f0))

    w_in = w_0i.min()  # incident photon energy = lowest xas energy
    e_min, e_max = args.e_range
    n_points = args.n_points
    w_in_window = np.linspace(w_in + e_min, w_in + e_max, n_points)

    spectrum_2d, w_out_window = convolve_sigma_averaged_tensor(
        mu_0i,
        mu_if,
        v_states,
        w_f0,
        w_0i,
        w_in_window,
        kappa_rad,
        Gamma_core,
        Gamma_emit=args.gamma_emit,
        n_out=args.n_out,
    )

    # first row: w_out axis, first column: w_in axis
    table = np.zeros((n_points + 1, len(w_out_window) + 1))
    table[0, 1:] = w_out_window
    table[1:, 0] = w_in_window
    table[1:, 1:] = spectrum_2d

    project_name = filename.rsplit(".", 1)[0]
    header = "first row: w_out / eV, first column: w_in / eV"
    np.savetxt(f"{project_name}_rixs.dat", table, fmt="%.6e", header=header)

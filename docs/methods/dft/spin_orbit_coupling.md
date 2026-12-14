# Spin-Orbit Coupling

The section [&DFT%SOC](#CP2K_INPUT.FORCE_EVAL.DFT.SOC) adds spin-orbit coupling to the total energy,
the forces and the stress tensor, with k-points or at the $\Gamma$ point.
[METHOD](#CP2K_INPUT.FORCE_EVAL.DFT.SOC.METHOD) chooses where the spin-orbit operator comes from:

- `GTH` (default): the spin-orbit part of the GTH pseudopotentials \[[](#Hartwigsen1998)\]; the
  `POTENTIAL` file must contain the spin-orbit coefficients of every element, as in
  `GTH_SOC_POTENTIALS`.
- `X2C`: the spin-orbit part of the exact two-component (X2C) Hamiltonian for all-electron atoms,
  with the two-electron spin-orbit terms approximated by screened nuclear charges
  \[[](#Boettger2000)\]. It needs [RELATIVISTIC](#CP2K_INPUT.FORCE_EVAL.DFT.RELATIVISTIC)
  `METHOD X2C` (GAPW, `POTENTIAL ALL`) and gives the spin-orbit coupling energy, spinor energies and
  band structures; forces, stress and `SELF_CONSISTENT` are not implemented.

## Spinors

At every k-point $\mathbf{k}$ of the SCF mesh, the Hamiltonian

$$
  h(\mathbf{k}) = \varepsilon(\mathbf{k}) \otimes 1
  + \sum_{\alpha=x,y,z} M^\alpha(\mathbf{k}) \otimes \sigma^\alpha ,
  \qquad
  M^\alpha_{nm}(\mathbf{k}) = \langle \psi_{n\mathbf{k}} | V^{\mathrm{SO},\alpha} | \psi_{m\mathbf{k}} \rangle
$$

is diagonalised in the space of all Kohn-Sham orbitals $\psi_{n\mathbf{k}}$ times spin up and spin
down. Here $\varepsilon(\mathbf{k})$ is the diagonal matrix of the Kohn-Sham orbital energies
$\varepsilon_{n\mathbf{k}}$, $\sigma^\alpha$ are the Pauli matrices and
$\sum_\alpha V^{\mathrm{SO},\alpha}\sigma^\alpha$ is the spin-orbit operator. The eigenvectors are
the spinors, the eigenvalues the spinor energies $\tilde\varepsilon_{j\mathbf{k}}$. The spin-orbit
coupling energy is

$$
  \Delta E^\mathrm{SO} = \sum_{\mathbf{k}} w_{\mathbf{k}}
  \Big[ \sum_{j}^{\mathrm{occ}} \tilde\varepsilon_{j\mathbf{k}}
  - 2 \sum_{n}^{\mathrm{occ}} \varepsilon_{n\mathbf{k}} \Big]
$$

with the k-point weights $w_{\mathbf{k}}$.

## Perturbative and self-consistent spin-orbit coupling

[SELF_CONSISTENT](#CP2K_INPUT.FORCE_EVAL.DFT.SOC.SELF_CONSISTENT) chooses how the spinors enter the
total energy.

- `SELF_CONSISTENT F` (default): the SCF runs without spin-orbit coupling. Afterwards the spinors
  are computed once and $E = E^\mathrm{DFT} + \Delta E^\mathrm{SO}$. The electron density is the one
  without spin-orbit coupling. As $\Delta E^\mathrm{SO}$ depends on all orbitals and orbital
  energies of the SCF, forces and stress contain the orbital response: a Z-vector equation with the
  Hartree and exchange-correlation kernel is solved by conjugate gradients (output lines
  `Z-VECTOR|`).
- `SELF_CONSISTENT T`: the spinors are computed in every SCF step and the electron density is the
  density of the occupied spinors. The total energy contains the expectation value of the spin-orbit
  operator, and forces and stress need no response equation. This needs
  [DIAGONALIZATION](#CP2K_INPUT.FORCE_EVAL.DFT.SCF.DIAGONALIZATION) with `ALGORITHM STANDARD` and
  density mixing.

## Input

```none
&DFT
  POTENTIAL_FILE_NAME GTH_SOC_POTENTIALS
  &KPOINTS
    SCHEME MONKHORST-PACK 4 4 4
    SYMMETRY OFF
  &END KPOINTS
  &SCF
    ADDED_MOS -1
    &MIXING
      METHOD BROYDEN_MIXING
    &END MIXING
  &END SCF
  &SOC
    METHOD GTH
  &END SOC
&END DFT
```

With k-points, the spinors are expanded in all Kohn-Sham orbitals of the SCF, which needs
`ADDED_MOS -1`. The output reports the spin-orbit coupling energy and the direct and indirect gap of
the spinors; [SPINOR_ENERGIES](#CP2K_INPUT.FORCE_EVAL.DFT.SOC.PRINT.SPINOR_ENERGIES) prints the
spinor energies at every k-point:

```none
 SOC| Spin-orbit coupling of the GTH pseudopotentials, Hartwigsen et al. 1998
 SOC| Self-consistent                                                            F
 SOC| Spin-orbit coupling energy [a.u.]                         -0.00229596586982
```

The line `ENERGY| Total FORCE_EVAL ( QS ) energy` contains the spin-orbit coupling energy.

## Limitations

- No hybrid functionals, no post-Hartree-Fock methods; `SELF_CONSISTENT` not with GAPW.
- Spin-restricted, non-magnetic systems with an even number of electrons.
- k-points without spatial symmetry (`SYMMETRY OFF`); time-reversal symmetry is used.
- Forces and stress without `SELF_CONSISTENT` need a local or gradient-corrected functional.

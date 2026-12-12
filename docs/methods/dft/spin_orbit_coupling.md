# Spin-Orbit Coupling

The section [&DFT%SOC](#CP2K_INPUT.FORCE_EVAL.DFT.SOC) adds spin-orbit coupling to the total energy,
the forces and the stress tensor of a GPW calculation, with k-points or at the $\Gamma$ point. The
spin-orbit operator is the spin-orbit part of the GTH pseudopotentials \[[](#Hartwigsen1998)\]; the
`POTENTIAL` file must therefore contain the spin-orbit coefficients of every element, as in
`GTH_SOC_POTENTIALS`.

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
$\sum_\alpha V^{\mathrm{SO},\alpha}\sigma^\alpha$ is the spin-orbit part of the pseudopotentials.
The eigenvectors are the spinors, the eigenvalues the spinor energies
$\tilde\varepsilon_{j\mathbf{k}}$. The spin-orbit coupling energy is

$$
  \Delta E^\mathrm{SO} = \sum_{\mathbf{k}} w_{\mathbf{k}}
  \Big[ \sum_{j}^{\mathrm{occ}} \tilde\varepsilon_{j\mathbf{k}}
  - 2 \sum_{n}^{\mathrm{occ}} \varepsilon_{n\mathbf{k}} \Big]
$$

with the k-point weights $w_{\mathbf{k}}$.

## Methods

[METHOD](#CP2K_INPUT.FORCE_EVAL.DFT.SOC.METHOD) chooses how the spinors enter the total energy.

- `PERTURBATIVE` (default): the SCF runs without spin-orbit coupling. Afterwards the spinors are
  computed once and $E = E^\mathrm{DFT} + \Delta E^\mathrm{SO}$. The electron density is the one
  without spin-orbit coupling. As $\Delta E^\mathrm{SO}$ depends on all orbitals and orbital
  energies of the SCF, forces and stress contain the orbital response: a Z-vector equation with the
  Hartree and exchange-correlation kernel is solved by conjugate gradients (output lines
  `Z-VECTOR|`).
- `SELF_CONSISTENT`: the spinors are computed in every SCF step and the electron density is the
  density of the occupied spinors. The total energy contains the expectation value of the spin-orbit
  operator, and forces and stress need no response equation. This method needs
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
    METHOD PERTURBATIVE
  &END SOC
&END DFT
```

With k-points, the spinors are expanded in all Kohn-Sham orbitals of the SCF, which needs
`ADDED_MOS -1`. The output reports the spin-orbit coupling energy and the direct and indirect gap of
the spinors; [SPINOR_ENERGIES](#CP2K_INPUT.FORCE_EVAL.DFT.SOC.PRINT.SPINOR_ENERGIES) prints the
spinor energies at every k-point:

```none
 SOC| Spin-orbit coupling of the GTH pseudopotentials, Hartwigsen et al. 1998
 SOC| Method                                                         PERTURBATIVE
 SOC| Spin-orbit coupling energy [a.u.]                         -0.00229596586982
```

The line `ENERGY| Total FORCE_EVAL ( QS ) energy` contains the spin-orbit coupling energy.

## Limitations

- GPW with GTH pseudopotentials; no GAPW, no hybrid functionals, no post-Hartree-Fock methods.
- Spin-restricted, non-magnetic systems with an even number of electrons. Metals need
  [SMEAR](#CP2K_INPUT.FORCE_EVAL.DFT.SCF.SMEAR): the spinors are then occupied with the smearing
  function of the SCF and one chemical potential, and the total energy is the free energy including
  the entropy term of the spinors. Forces and stress of `PERTURBATIVE` with smearing need
  `METHOD FERMI_DIRAC`.
- k-points without spatial symmetry (`SYMMETRY OFF`); time-reversal symmetry is used.
- Forces and stress of `PERTURBATIVE` need a local or gradient-corrected functional.

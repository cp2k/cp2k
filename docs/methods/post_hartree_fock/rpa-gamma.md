# RPA for molecules and large cells (RI-RS)

For molecules and for large cells at the $\Gamma$-point, CP2K computes the RPA total energy of the
simulation cell,

$$
E^\text{RPA} = E^\text{DFT} - E^\text{xc} + E^\text{EXX} + E_\text{c}^\text{RPA}\,,
$$

where $E^\text{DFT}$ is the DFT total energy, $E^\text{xc}$ the exchange-correlation energy of the
DFT functional, $E^\text{EXX}$ the exact exchange energy and $E_\text{c}^\text{RPA}$ the RPA
correlation energy. $E^\text{EXX}$ and $E_\text{c}^\text{RPA}$ are evaluated with the SCF orbitals
of a calculation without the section [DFT/KPOINTS](#CP2K_INPUT.FORCE_EVAL.DFT.KPOINTS). The cell can
be non-periodic (molecules) or periodic in one, two or three directions
([PERIODIC](#CP2K_INPUT.FORCE_EVAL.SUBSYS.CELL.PERIODIC)). Nuclear gradients and the stress tensor
are not implemented yet. For crystals with a small unit cell and *k*-point sampling, see
[](rpa-kpoints.md); for an introduction to RPA and for the other RPA implementations in CP2K, see
[](rpa.md).

## Real-space resolution of the identity (RI-RS)

The real-space resolution of the identity (RI-RS) \[[](#Duchemin2019), [](#Duchemin2021)\] replaces
the three-center integrals $(\mu\nu|P)$ of two Gaussian basis functions $\phi_\mu$, $\phi_\nu$ and
an RI basis function $\varphi_P$ by the values of the basis functions on a small set of real-space
grid points $\mathbf{r}_\ell$ around every atom:

$$
(\mu\nu|P) \approx \sum_\ell \phi_\mu(\mathbf{r}_\ell)\,\phi_\nu(\mathbf{r}_\ell)\, Z_{\ell P}\,.
$$

The fit coefficients $Z_{\ell P}$ are computed once. Without *k*-points, the RI functions of an atom
are fitted on the grid points in a sphere around this atom, so that $Z_{\ell P}$ and the values
$\phi_\mu(\mathbf{r}_\ell)$ are sparse matrices in a large cell \[[](#Tyagi2026b)\]. The density
response $\chi$ and the exact exchange energy then follow from multiplications of sparse matrices,
as in the [*GW* algorithm for large molecules and large cells](../electronic_structure/band/gw.md)
and in the [RI-RS Hartree-Fock exchange without *k*-points](../dft/hartree-fock/ri_rs_gamma.md).
CP2K builds the RI basis and the grid points automatically, see [Input](#input).

## Theory

All matrices are real. In a periodic cell, $\phi_\mu(\mathbf{r}_\ell)$ is the sum of the basis
function $\mu$ over all cells. As for *GW*, CP2K computes the Green's function on the RI-RS grid
points in imaginary time $i\tau$ from the SCF orbitals $\psi_n$ and their energies $\varepsilon_n$
(here for $\tau>0$, sum over empty orbitals, Fermi energy $\varepsilon_\text{F}$),

$$
G_{\ell\ell'}(i\tau) = -\sum_n^\text{empty} \psi_n(\mathbf{r}_\ell)\,\psi_n(\mathbf{r}_{\ell'})\,
e^{-\tau|\varepsilon_n-\varepsilon_\text{F}|}\,.
$$

For $\tau<0$, the sum runs over the occupied orbitals and the sign is positive. The density response
is an element-wise product, which is projected onto the RI basis functions $P, Q$ with the RI-RS
coefficients $Z_{\ell P}$:

$$
\chi_{\ell\ell'}(i\tau) = -2\, G_{\ell\ell'}(i\tau)\, G_{\ell'\ell}(-i\tau)\,, \qquad
\chi_{PQ}(i\tau) = \sum_{\ell\ell'} Z_{\ell P}\,\chi_{\ell\ell'}(i\tau)\,Z_{\ell' Q}\,.
$$

The factor 2 accounts for the two spin states of a closed-shell system; in a spin-unrestricted
calculation, the two spins are summed. A cosine transform on the minimax grid gives
$\chi_{PQ}(i\omega)$ and the dielectric matrix

$$
\varepsilon(i\omega) = 1 + V^{1/2}\, M^{-1}\, \chi(i\omega)\, M^{-1}\, V^{1/2}
$$

with the Coulomb matrix $V_{PQ}$ and the RI metric matrix $M_{PQ}$ in the RI basis; in a periodic
cell, both are lattice sums at $\mathbf{q}=\mathbf{0}$. The trace of the logarithm follows from the
Cholesky decomposition $\varepsilon = LL^\text{T}$, and the frequency integral is a sum over the
minimax frequencies $\omega_j$ with weights $w_j$:

$$
E_\text{c}^\text{RPA} = \frac{1}{2\pi}\sum_{j}w_j\sum_P
\left[2\ln L_{PP}(i\omega_j) - \varepsilon_{PP}(i\omega_j) + 1\right]\,.
$$

These are the formulas of the [*k*-point implementation](rpa-kpoints.md) for a single point
$\mathbf{q}=\mathbf{0}$. $E^\text{EXX}$ is the exchange energy of the
[RI-RS Hartree-Fock exchange without *k*-points](../dft/hartree-fock/ri_rs_gamma.md) with the SCF
density matrix and the full exchange ($\alpha_\text{x}=1$).

## Input

The calculation is activated via the
[RI_RS_RPA](#CP2K_INPUT.FORCE_EVAL.DFT.XC.WF_CORRELATION.RI_RS_RPA) section in a calculation without
the section `KPOINTS`:

```none
&DFT
  ...
  &XC
    &XC_FUNCTIONAL PBE
    &END XC_FUNCTIONAL
    &WF_CORRELATION
      &RI_RS_RPA
        NUM_TIME_FREQ_POINTS 10
        &RI_RS
          &AUTO_RI
            RI_AO_RATIO 3
          &END AUTO_RI
          &GRID_OPTIMIZATION
          &END GRID_OPTIMIZATION
        &END RI_RS
      &END RI_RS_RPA
    &END WF_CORRELATION
  &END XC
&END DFT
```

The keywords and convergence parameters are:

- [NUM_TIME_FREQ_POINTS](#CP2K_INPUT.FORCE_EVAL.DFT.XC.WF_CORRELATION.RI_RS_RPA.NUM_TIME_FREQ_POINTS):
  Number of points of the minimax imaginary-time and imaginary-frequency grids. 8 to 12 points are
  usually sufficient for semiconductors and insulators; the computation time of
  $E_\text{c}^\text{RPA}$ increases linearly with this number.
- [RI_RS/AUTO_RI](#CP2K_INPUT.FORCE_EVAL.DFT.XC.WF_CORRELATION.RI_RS_RPA.RI_RS.AUTO_RI) with
  [RI_AO_RATIO](#CP2K_INPUT.FORCE_EVAL.DFT.XC.WF_CORRELATION.RI_RS_RPA.RI_RS.AUTO_RI.RI_AO_RATIO):
  Automatic RI basis. `RI_AO_RATIO` is the number of RI basis functions per Gaussian basis function
  (default: 3). Without the subsection, the RI basis set of `&KIND` is used
  (`BASIS_SET RI_AUX ...`).
- [RI_RS/GRID_OPTIMIZATION](#CP2K_INPUT.FORCE_EVAL.DFT.XC.WF_CORRELATION.RI_RS_RPA.RI_RS.GRID_OPTIMIZATION)
  with
  [RS_AO_RATIO](#CP2K_INPUT.FORCE_EVAL.DFT.XC.WF_CORRELATION.RI_RS_RPA.RI_RS.GRID_OPTIMIZATION.RS_AO_RATIO):
  Automatic RI-RS grid. `RS_AO_RATIO` is the number of RI-RS grid points per Gaussian basis function
  (default: 7). Without the subsection, a tabulated grid is used
  ([GRID_SELECT](#CP2K_INPUT.FORCE_EVAL.DFT.XC.WF_CORRELATION.RI_RS_RPA.RI_RS.GRID_SELECT), elements
  up to Kr).
- [EPS_FILTER](#CP2K_INPUT.FORCE_EVAL.DFT.XC.WF_CORRELATION.RI_RS_RPA.EPS_FILTER): Threshold of the
  sparse matrices. A smaller value is more accurate and more expensive.

The output lists the three energies in Hartree:

```none
RI-RS-RPA| Exact exchange energy E^EXX:
RI-RS-RPA| RPA correlation energy E_c^RPA:
RI-RS-RPA| Total energy E^DFT-E^xc+E^EXX+E_c^RPA:
```

As an example, the table lists the energies of the cubic silicon supercell with 64 atoms of the
[HFX example](../dft/hartree-fock/ri_rs_gamma.md) (PBE orbitals, basis set `DZVP-MOLOPT-SR-GTH`,
`RI_AO_RATIO 3`, 10 time and frequency points) for three RI-RS grids, in Hartree, and the
computation time on 32 cores:

| RI-RS grid                       | Grid points | $E^\text{EXX}$ | $E_\text{c}^\text{RPA}$ | Total energy | Time    |
| -------------------------------- | ----------- | -------------- | ----------------------- | ------------ | ------- |
| `RS_AO_RATIO 7` (default)        | 5824        | -68.5610       | -9.4455                 | -252.4107    | 2.5 min |
| `RS_AO_RATIO 18`                 | 14976       | -68.5600       | -9.4438                 | -252.4081    | 5 min   |
| tabulated grid (`GRID_SELECT 1`) | 27904       | -68.5596       | -9.4439                 | -252.4078    | 17 min  |

With the default grid, the total energy differs by 2.9 mHa (45 µHa per atom) from the tabulated
grid, with `RS_AO_RATIO 18` by 0.3 mHa (4 µHa per atom). We recommend `RS_AO_RATIO 18` for RPA total
energies, as for the [*k*-point implementation](rpa-kpoints.md). Most of the computation time is the
fit of $Z_{\ell P}$, which is done once and grows linearly with the number of atoms. The orbitals
can come from a diagonalization or from the orbital transformation method
([OT](#CP2K_INPUT.FORCE_EVAL.DFT.SCF.OT)); the empty orbitals are computed after the SCF, and no
[ADDED_MOS](#CP2K_INPUT.FORCE_EVAL.DFT.SCF.ADDED_MOS) are needed.

## Practical recommendations

- **Coulomb interaction:** For molecules, $E^\text{EXX}$ and $E_\text{c}^\text{RPA}$ use the bare
  Coulomb interaction. In a three-dimensional cell, the Coulomb matrix is the lattice sum without
  the diverging term, and $E^\text{EXX}$ contains the same correction for this term as the *k*-point
  code: a supercell of $N \times N \times N$ unit cells gives $E^\text{EXX}$ of the *k*-point
  calculation on an $N \times N \times N$ mesh that contains the $\Gamma$-point. In cells that are
  periodic in one or two directions, $E^\text{EXX}$ uses the Coulomb interaction truncated at half
  the shortest periodic lattice vector.
- **Size of the supercell:** The supercell replaces the *k*-point mesh and is a convergence
  parameter. The $\mathbf{q}=\mathbf{0}$ term of $E^\text{EXX}$ is incomplete for every supercell,
  as for a *k*-point mesh that contains the $\Gamma$-point (see the
  [practical recommendations](rpa-kpoints.md#practical-recommendations) of the *k*-point code),
  which causes an error that decreases with the inverse volume of the supercell. For a crystal with
  a small unit cell, the *k*-point code is much faster than a supercell.
- **RI metric:** A molecule uses the truncated Coulomb interaction as RI metric
  ([CUTOFF_RADIUS_RI](#CP2K_INPUT.FORCE_EVAL.DFT.XC.WF_CORRELATION.RI_RS_RPA.CUTOFF_RADIUS_RI)), a
  periodic cell $\text{erfc}(\omega r)/r$. The default of
  [RI_CUTOFF_ATTENUATION](#CP2K_INPUT.FORCE_EVAL.DFT.XC.WF_CORRELATION.RI_RS_RPA.RI_CUTOFF_ATTENUATION)
  $\omega$ is 0.8 bohr$^{-1}$ without *k*-points and 0.3 bohr$^{-1}$ with *k*-points. The shorter
  range keeps the fit of $Z_{\ell P}$ local, which is what makes large cells affordable; with a
  small RI basis, a smaller value is more accurate and more expensive.
- **Comparison with a *k*-point calculation:** For silicon, diamond and LiF, the
  $3 \times 3 \times 3$ supercell and the *k*-point calculation on the $3 \times 3 \times 3$ mesh
  give the same $E^\text{EXX}$ within $4\cdot10^{-7}$ Ha per unit cell. $E_\text{c}^\text{RPA}$
  differs by 0.1 mHa (silicon), 0.4 mHa (diamond) and 0.01 mHa (LiF) per unit cell with
  `RI_AO_RATIO 3`: the RI-RS fit does not conserve the charge of the density response exactly, and
  the *k*-point code removes this charge at every $\mathbf{q}$ of the mesh, the supercell code only
  for the total charge of the supercell. The difference vanishes with a larger RI basis. Such a
  comparison needs the same
  [TIKHONOV](#CP2K_INPUT.FORCE_EVAL.DFT.XC.WF_CORRELATION.RI_RS_RPA.RI_RS.TIKHONOV),
  [REGULARIZATION_RI](#CP2K_INPUT.FORCE_EVAL.DFT.XC.WF_CORRELATION.RI_RS_RPA.REGULARIZATION_RI) and
  `RI_CUTOFF_ATTENUATION` in both inputs (the defaults differ),
  [D_LP_COMPUTATION](#CP2K_INPUT.FORCE_EVAL.DFT.XC.WF_CORRELATION.RI_RS_RPA.RI_RS.D_LP_COMPUTATION)
  `ANALYTIC` and the same `AUTO_RI` settings, and a plane-wave cutoff that gives commensurate grids
  in the unit cell and in the supercell.
- **Molecules:** For the water molecule, $E_\text{c}^\text{RPA}$ agrees within 0.15 mHa with the
  [RPA implementation for molecules](rpa-quartic.md) (`RI_RPA`) with the same basis sets.
- **Occupations:** Without *k*-points, the occupations have to be integer; Fermi-Dirac smearing
  stops with an error message. Closed-shell (RKS) and unrestricted (UKS) calculations are available,
  ROKS is not.
- **Restart of $Z_{\ell P}$:** Without *k*-points, the RPA neither reads nor writes a restart file
  of $Z_{\ell P}$.

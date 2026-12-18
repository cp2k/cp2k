# HFX with RI-RS for Molecules and Large Cells

Without the section [DFT/KPOINTS](#CP2K_INPUT.FORCE_EVAL.DFT.KPOINTS), the section
[HF/RI_RS](#CP2K_INPUT.FORCE_EVAL.DFT.XC.HF.RI_RS) computes the Hartree-Fock exchange (HFX) of
hybrid functionals such as PBE0 and HSE06 for molecules and for cells at the $\Gamma$-point. The
cell can be non-periodic or periodic in one, two or three directions
([PERIODIC](#CP2K_INPUT.FORCE_EVAL.SUBSYS.CELL.PERIODIC)). The implementation uses the real-space
resolution of the identity (RI-RS) \[[](#Duchemin2019), [](#Duchemin2021)\] with the sparse matrices
on real-space grid points of the RI-RS *GW* algorithm for large systems \[[](#Tyagi2026b)\]. The
exchange matrix of the SCF and the exchange energy are available, for restricted and unrestricted
Kohn-Sham calculations and together with [ADMM](./admm). Forces and the stress tensor are not
implemented yet; CP2K stops if they are requested. For crystals with a small unit cell and k-point
sampling, see [HFX with RI-RS and k-points](./ri_rs_kpoints).

## Application domain

RI-RS HFX without k-points is made for systems that need a large cell or that have no lattice:
molecules, wires, slabs, and supercells of defects, interfaces and disordered structures. The
supercell takes the role of the k-point mesh. After the set-up of a geometry, an SCF step needs only
multiplications of sparse matrices and no integrals, and the number of non-zero elements of these
matrices grows linearly with the number of atoms. The same RI basis, RI-RS grid and fit coefficients
are used by the [RI-RS *GW*](../../electronic_structure/band/gw) and the
[RI-RS RPA](../../post_hartree_fock/rpa-gamma) without k-points.

For a crystal with a small unit cell, [HFX with RI-RS and k-points](./ri_rs_kpoints) is much faster
than a supercell: for silicon, the k-point calculation on a $3 \times 3 \times 3$ mesh takes 20 s
and the equivalent supercell with 54 atoms 290 s on the same compute node.

## Brief theory recap

The following symbols are used: $\phi_\mu(\mathbf{r})$ is the atomic orbital (AO) $\mu$, $\varphi_P$
is the RI basis function $P$, $\mathbf{r}_\ell$ is the RI-RS grid point $\ell$, $\sigma$ is the
spin, and $P^\sigma_{\mu\nu}$ is the density matrix of the SCF. The grid points lie around the
atoms. In a periodic cell, $\phi_\mu(\mathbf{r}_\ell)$ is the sum of the AO $\mu$ over all cells,
and all matrices belong to the $\Gamma$-point and are real.

**RI-RS.** RI-RS replaces the three-center integrals $(\mu\nu|P)$ of the AO pair $\mu\nu$ and the RI
function $P$ by the AO values at the grid points and fit coefficients $Z_{\ell P}$,
$(\mu\nu|P) \approx \sum_\ell \phi_\mu(\mathbf{r}_\ell)\,\phi_\nu(\mathbf{r}_\ell)\,Z_{\ell P}$.
$Z_{\ell P}$ is the least-squares fit \[[](#Duchemin2019)\] to the integrals
$d_{\ell P} = \sum_{\mu\nu} \phi_\mu(\mathbf{r}_\ell)\,\phi_\nu(\mathbf{r}_\ell)\,(\mu\nu|P)$. The
RI functions of an atom are fitted on the grid points in a sphere around this atom
\[[](#Tyagi2026b)\], so that $Z_{\ell P}$ is a sparse matrix and the fits of different atoms are
independent of each other. Inserting the fit into the RI formula of the four-center integrals gives
the exchange interaction between two grid points $\mathbf{r}_\ell$ and $\mathbf{r}_{\ell'}$,

$$
V^\text{x}_{\ell\ell'} = \sum_{PQ} Z_{\ell P}\,
\big[\mathbf{M}^{-1}\,\mathbf{V}^\text{x}\,\mathbf{M}^{-1}\big]_{PQ}\,Z_{\ell' Q}\,.
$$

$M_{PQ}$ is the matrix of the RI metric between the RI functions $P$ and $Q$: the truncated Coulomb
interaction for molecules
([CUTOFF_RADIUS_RI](#CP2K_INPUT.FORCE_EVAL.DFT.XC.HF.RI_RS.CUTOFF_RADIUS_RI)) and
$\text{erfc}(\omega r)/r$ in periodic cells ($\omega$ is
[RI_CUTOFF_ATTENUATION](#CP2K_INPUT.FORCE_EVAL.DFT.XC.HF.RI_RS.RI_CUTOFF_ATTENUATION)). Its inverse
is regularized ([REGULARIZATION_RI](#CP2K_INPUT.FORCE_EVAL.DFT.XC.HF.RI_RS.REGULARIZATION_RI)).
$V^\text{x}_{PQ}$ is the matrix of the exchange interaction between $P$ and $Q$: the Coulomb
interaction $1/r$ (`COULOMB`), the Coulomb interaction truncated at a radius (`TRUNCATED`), the
short-range interaction $\text{erfc}(\omega_\text{x} r)/r$ (`SHORTRANGE`) or the mixture
$a/r + b\,\text{erf}(\omega_\text{x} r)/r$ (`MIX_CL`). In a periodic cell, $M_{PQ}$ and
$V^\text{x}_{PQ}$ are lattice sums. All three quantities are computed once for every geometry. They
do not depend on the density matrix.

**Exchange matrix.** In every SCF step, the density matrix is taken to the grid points and
multiplied element by element with the exchange interaction,

$$
D^\sigma_{\ell\ell'} = \sum_{\mu\nu} \phi_\mu(\mathbf{r}_\ell)\,P^\sigma_{\mu\nu}\,
\phi_\nu(\mathbf{r}_{\ell'})\,, \qquad
K^\sigma_{\mu\nu} = -\alpha_\text{x} \sum_{\ell\ell'} \phi_\mu(\mathbf{r}_\ell)\,
\big[V^\text{x}_{\ell\ell'}\,D^\sigma_{\ell\ell'}\big]\,\phi_\nu(\mathbf{r}_{\ell'})\,,
$$

with the fraction $\alpha_\text{x}$ of exchange
([FRACTION](#CP2K_INPUT.FORCE_EVAL.DFT.XC.HF.FRACTION)). $K^\sigma_{\mu\nu}$ is added to the
Kohn-Sham matrix. The exchange energy of the simulation cell is

$$
E_\text{x} = -\frac{\alpha_\text{x}}{2} \sum_\sigma \sum_{\ell\ell'}
V^\text{x}_{\ell\ell'}\,\big[D^\sigma_{\ell\ell'}\big]^2
= \frac{1}{2} \sum_\sigma \text{Tr}\big[\mathbf{K}^\sigma\,\mathbf{P}^\sigma\big]\,,
$$

and $K^\sigma_{\mu\nu}$ is the exact derivative of $E_\text{x}$ with respect to the density matrix.
The formulas are written for one spin $\sigma$ (UKS); in a spin-restricted calculation both spins
are equal.

**Sparse matrices.** $\phi_\mu(\mathbf{r}_\ell)$ and $Z_{\ell P}$ are sparse in a large cell,
because an AO and the fit of an RI function reach only the grid points around their atom.
$D^\sigma_{\ell\ell'}$ and $V^\text{x}_{\ell\ell'}$ are never stored as full matrices: they are
built and multiplied for one batch of grid points $\ell$ after the other, as the Green's function
and the screened interaction in the RI-RS *GW* \[[](#Tyagi2026b)\]. The batches of
$V^\text{x}_{\ell\ell'}$ do not depend on the density matrix and are kept between the SCF steps if
the memory allows it; the later SCF steps are then about two times faster than the first one.

**$\mathbf{G}=\mathbf{0}$ term.** In a three-dimensional cell, the $\mathbf{G}=\mathbf{0}$ term of
the lattice sum of the exchange interaction is not fitted but added analytically to
$K^\sigma_{\mu\nu}$ and $E_\text{x}$ through the overlap matrix, as with k-points: the diverging
term of `COULOMB` and `MIX_CL` and the finite term of `SHORTRANGE` and `TRUNCATED`. A supercell of
$N \times N \times N$ unit cells then gives the energy of the k-point calculation on an
$N \times N \times N$ mesh that contains the $\Gamma$-point. In a two-dimensional cell, the constant
part of the $\mathbf{G}_\parallel=\mathbf{0}$ term is added in the same way.

## Simple example (HSE06 for a silicon supercell)

The input below computes the HSE06 energy of a cubic silicon supercell with 64 atoms. It starts from
the restart file of a PBE calculation with the same basis set and cell. As with k-points, only the
two subsections [AUTO_RI](#CP2K_INPUT.FORCE_EVAL.DFT.XC.HF.RI_RS.AUTO_RI) and
[GRID_OPTIMIZATION](#CP2K_INPUT.FORCE_EVAL.DFT.XC.HF.RI_RS.GRID_OPTIMIZATION) are needed in
`&RI_RS`: CP2K then builds the RI basis and the RI-RS grid itself. No RI basis set is given in
`&KIND`.

```none
&GLOBAL
  PROJECT Si64_HSE06
  RUN_TYPE ENERGY
&END GLOBAL
&FORCE_EVAL
  &DFT
    BASIS_SET_FILE_NAME BASIS_MOLOPT
    POTENTIAL_FILE_NAME GTH_POTENTIALS
    SORT_BASIS EXP
    !start from a converged PBE calculation
    WFN_RESTART_FILE_NAME Si64_PBE-RESTART.wfn
    &MGRID
      CUTOFF 400
      REL_CUTOFF 50
    &END MGRID
    &SCF
      EPS_SCF 1.0E-6
      SCF_GUESS RESTART
      &MIXING
        METHOD BROYDEN_MIXING
        ALPHA 0.2
        BETA 0.5
      &END MIXING
    &END SCF
    &XC
      &XC_FUNCTIONAL
        &PBE
          SCALE_X 0.0
          SCALE_C 1.0
        &END PBE
        &XWPBE
          SCALE_X -0.25
          SCALE_X0 1.0
          OMEGA 0.11
        &END XWPBE
      &END XC_FUNCTIONAL
      &HF
        FRACTION 0.25
        &INTERACTION_POTENTIAL
          POTENTIAL_TYPE SHORTRANGE
          OMEGA 0.11
        &END INTERACTION_POTENTIAL
        &RI_RS
          &AUTO_RI
            RI_AO_RATIO 3
          &END AUTO_RI
          &GRID_OPTIMIZATION
          &END GRID_OPTIMIZATION
        &END RI_RS
      &END HF
    &END XC
  &END DFT
  &SUBSYS
    &CELL
      ABC 5.431 5.431 5.431
      MULTIPLE_UNIT_CELL 2 2 2
    &END CELL
    &TOPOLOGY
      MULTIPLE_UNIT_CELL 2 2 2
    &END TOPOLOGY
    &COORD
      Si 0.00000 0.00000 0.00000
      Si 0.00000 2.71550 2.71550
      Si 2.71550 0.00000 2.71550
      Si 2.71550 2.71550 0.00000
      Si 1.35775 1.35775 1.35775
      Si 1.35775 4.07325 4.07325
      Si 4.07325 1.35775 4.07325
      Si 4.07325 4.07325 1.35775
    &END COORD
    &KIND Si
      BASIS_SET DZVP-MOLOPT-SR-GTH
      POTENTIAL GTH-PBE-q4
    &END KIND
  &END SUBSYS
&END FORCE_EVAL
```

The output lists the size and the computation time of the exchange:

```none
RI-RS HFX: RI-RS grid points                                               5824
RI-RS HFX: RI basis functions                                              2496
RI-RS HFX: set-up of the geometry,                       Execution time   60.4 s
RI-RS HFX: first exchange build,                         Execution time    1.0 s
```

The set-up (RI basis, RI-RS grid and fit coefficients $Z_{\ell P}$) is done once for a geometry. The
SCF converges in 11 steps to the total energy -251.75273 Ha, and the whole calculation takes about
70 s on 32 cores. With the tabulated grid (`GRID_SELECT 1` instead of `&GRID_OPTIMIZATION`, 27904
instead of 5824 grid points), the total energy changes by 0.3 mHa (4 µHa per atom), and the set-up
and the exchange builds take about ten times longer.

For PBE0, use `POTENTIAL_TYPE COULOMB` and the PBE functional with `SCALE_X 0.75`. For a molecule,
set `PERIODIC NONE` in the sections [CELL](#CP2K_INPUT.FORCE_EVAL.SUBSYS.CELL) and
[POISSON](#CP2K_INPUT.FORCE_EVAL.DFT.POISSON) (with a Poisson solver for non-periodic systems); the
section `&RI_RS` stays the same. More inputs (molecules, wires, slabs and three-dimensional cells
with all four interactions, UKS, ADMM, RI basis sets from `&KIND`) are in the directory
`tests/QS/regtest-hfx-ri-rs-gamma`.

## Practical advice

- **Start from a converged PBE calculation**
  ([SCF_GUESS RESTART](#CP2K_INPUT.FORCE_EVAL.DFT.SCF.SCF_GUESS)). The RI basis of
  [AUTO_RI](#CP2K_INPUT.FORCE_EVAL.DFT.XC.HF.RI_RS.AUTO_RI) is fitted to the orbitals of the SCF
  guess. The PBE orbitals are already close to the hybrid ones, so the RI basis fits well and the
  SCF needs few steps. Without such a restart file,
  [REBUILD_INTERVAL](#CP2K_INPUT.FORCE_EVAL.DFT.XC.HF.RI_RS.AUTO_RI.REBUILD_INTERVAL) builds the RI
  basis again during the SCF.
- **RI basis**: either [AUTO_RI](#CP2K_INPUT.FORCE_EVAL.DFT.XC.HF.RI_RS.AUTO_RI) or an RI basis set
  given in `&KIND` (`BASIS_SET RI_AUX ...`) without the subsection `AUTO_RI`. With `AUTO_RI`,
  [RI_AO_RATIO](#CP2K_INPUT.FORCE_EVAL.DFT.XC.HF.RI_RS.AUTO_RI.RI_AO_RATIO) is the number of RI
  functions per AO basis function (default 3). Larger values are more accurate and need more time
  and memory. Compare values such as 3, 4 and 5 until the energy differences of interest are
  converged.
- **RI-RS grid**: either
  [GRID_OPTIMIZATION](#CP2K_INPUT.FORCE_EVAL.DFT.XC.HF.RI_RS.GRID_OPTIMIZATION), where
  [RS_AO_RATIO](#CP2K_INPUT.FORCE_EVAL.DFT.XC.HF.RI_RS.GRID_OPTIMIZATION.RS_AO_RATIO) is the number
  of grid points per AO basis function (default 7), or a tabulated grid
  ([GRID_SELECT](#CP2K_INPUT.FORCE_EVAL.DFT.XC.HF.RI_RS.GRID_SELECT), elements up to Kr). More grid
  points are more accurate and need more time and memory.
- **Interaction**: molecules and three-dimensional cells take
  [POTENTIAL_TYPE](#CP2K_INPUT.FORCE_EVAL.DFT.XC.HF.INTERACTION_POTENTIAL.POTENTIAL_TYPE) `COULOMB`
  (Hartree-Fock, PBE0), `TRUNCATED`, `SHORTRANGE` (HSE06) and `MIX_CL` (CAM-B3LYP, ωB97X). Cells
  that are periodic in one or two directions take `TRUNCATED` and `SHORTRANGE`; the full Coulomb
  interaction (`COULOMB`, `MIX_CL`) stops with an error message there. The truncation radius of
  `TRUNCATED`
  ([CUTOFF_RADIUS](#CP2K_INPUT.FORCE_EVAL.DFT.XC.HF.INTERACTION_POTENTIAL.CUTOFF_RADIUS)) should be
  smaller than half the distance between the lattice planes of the periodic directions; CP2K prints
  a warning otherwise.
- **Size of the cell**: the supercell replaces the k-point mesh and is a convergence parameter. In a
  three-dimensional cell, the energy of a supercell of $N \times N \times N$ unit cells is the
  energy of the k-point calculation on the $N \times N \times N$ mesh that contains the
  $\Gamma$-point.
- **RI metric**: in a periodic cell, the default of
  [RI_CUTOFF_ATTENUATION](#CP2K_INPUT.FORCE_EVAL.DFT.XC.HF.RI_RS.RI_CUTOFF_ATTENUATION) is 0.8
  bohr$^{-1}$ without k-points and 0.3 bohr$^{-1}$ with k-points. The shorter range keeps the fit of
  $Z_{\ell P}$ local, which is what makes large cells affordable; with a small RI basis, a smaller
  value is more accurate and more expensive.
- **Accuracy**: for silicon, diamond and LiF, the $3 \times 3 \times 3$ supercell and the k-point
  calculation on the $3 \times 3 \times 3$ mesh agree within $5\cdot10^{-7}$ Ha per unit cell in the
  total energy (HF, PBE0 and HSE06, `RI_AO_RATIO 3`). Such a comparison needs the same
  [TIKHONOV](#CP2K_INPUT.FORCE_EVAL.DFT.XC.HF.RI_RS.TIKHONOV),
  [REGULARIZATION_RI](#CP2K_INPUT.FORCE_EVAL.DFT.XC.HF.RI_RS.REGULARIZATION_RI) and
  `RI_CUTOFF_ATTENUATION` in both inputs (the defaults differ),
  [D_LP_COMPUTATION](#CP2K_INPUT.FORCE_EVAL.DFT.XC.HF.RI_RS.D_LP_COMPUTATION) `ANALYTIC`, the same
  `AUTO_RI` settings and a plane-wave cutoff that gives commensurate grids in the unit cell and in
  the supercell. Against the four-center exchange of the same cell, the total energy of a
  $4 \times 4$ supercell of a hexagonal boron nitride monolayer (32 atoms) differs by 1.4 mHa
  (truncated interaction, 4 Å) and 0.9 mHa (short-range interaction, $\omega_\text{x} = 0.3$) with
  `RI_AO_RATIO 3`, and by less than 1 mHa with `RI_AO_RATIO 4` and 5.
- **ADMM**: RI-RS HFX works together with [ADMM](./admm), which makes the calculation much faster
  for large basis sets.
- **Memory**: the batches of $V^\text{x}_{\ell\ell'}$ are kept between the SCF steps if they need at
  most half of the available memory, and they are built again in every SCF step otherwise. With
  [PRINT_LEVEL](#CP2K_INPUT.GLOBAL.PRINT_LEVEL) `MEDIUM`, the output lists the number of kept
  batches and their memory per MPI process.

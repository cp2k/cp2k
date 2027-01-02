# HFX with RI-RS

The section [HF/RI_RS](#CP2K_INPUT.FORCE_EVAL.DFT.XC.HF.RI_RS) computes the Hartree-Fock exchange
(HFX) of hybrid functionals such as PBE0 and HSE06 in calculations with k-point sampling. It uses
the real-space resolution of the identity (RI-RS) \[[](#Duchemin2019), [](#Duchemin2021)\], the same
technique as the [*GW* band structures with k-points](../../electronic_structure/band/gw). The
exchange matrix of the SCF, the energy, the forces, the stress tensor and the band structure are
available. Without the section [DFT/KPOINTS](#CP2K_INPUT.FORCE_EVAL.DFT.KPOINTS), the same input
section computes the exchange of molecules and of large cells at the $\Gamma$-point, see
[Molecules and large cells without k-points](#molecules-and-large-cells-without-k-points).

## Application domain

With k-points, RI-RS HFX is made for small unit cells with dense k-point meshes and diffuse basis
sets, for example the augmented basis sets `aug-DZVP-MOLOPT-GTH-qN-tier-1` and
`aug-TZVP-MOLOPT-GTH-qN-tier-1` of the file `BASIS_AUG_MOLOPT_GTH`. For such calculations it needs
far less memory than [RI-HFX with k-points](./ri_kpoints) \[[](#Bussy2024)\]. It also works with the
full Coulomb interaction (`POTENTIAL_TYPE COULOMB`); no truncation radius has to be chosen.

Without k-points, RI-RS HFX is made for systems that need a large cell or that have no lattice:
molecules, wires, slabs, and supercells of defects, interfaces and disordered structures. The
supercell takes the role of the k-point mesh. For a crystal with a small unit cell, the k-point
calculation is much faster than the equivalent supercell.

## Brief theory recap

The following symbols are used: $\phi_\mu^{\mathbf{R}}(\mathbf{r})$ is the atomic orbital (AO) $\mu$
in the cell with lattice vector $\mathbf{R}$, $\varphi_P$ is the RI basis function $P$, and
$\mathbf{r}_\ell$ is the RI-RS grid point $\ell$ in the cell $\mathbf{R}=\mathbf{0}$. The grid
points lie around the atoms. $N_k$ is the number of k-points of the SCF mesh, $\sigma$ is the spin,
and $P^\sigma_{\mu\nu}(\mathbf{k})$ is the density matrix of the SCF at the k-point $\mathbf{k}$.

**RI-RS.** RI-RS replaces the three-center integrals $(\mu\nu|P)$ of the AO pair $\mu\nu$ and the RI
function $P$ by the AO values at the grid points and fit coefficients $Z_{\ell P}$,
$(\mu\nu|P) \approx \sum_\ell \phi_\mu(\mathbf{r}_\ell)\,\phi_\nu(\mathbf{r}_\ell)\,Z_{\ell P}$.
$Z_{\ell P}$ is the least-squares fit \[[](#Duchemin2019)\] to the integrals
$d_{\ell P} = \sum_{\mu\nu} \phi_\mu(\mathbf{r}_\ell)\,\phi_\nu(\mathbf{r}_\ell)\,(\mu\nu|P)$. With
k-points, the fit is done for every point $\mathbf{q}$ of the mesh and gives
$Z_{\ell P}(\mathbf{q})$. Inserting the fit into the RI formula of the four-center integrals gives
the exchange interaction between two grid points $\mathbf{r}_\ell$ and $\mathbf{r}_{\ell'}$,

$$
V^\text{x}_{\ell\ell'}(\mathbf{q}) = \sum_{PQ} Z_{\ell P}(\mathbf{q})\,
\big[\mathbf{M}^{-1}(\mathbf{q})\,\mathbf{V}^\text{x}(\mathbf{q})\,
\mathbf{M}^{-1}(\mathbf{q})\big]_{PQ}\,
Z^*_{\ell' Q}(\mathbf{q})\,.
$$

$M_{PQ}(\mathbf{q})$ is the matrix of the RI metric $\text{erfc}(\omega r)/r$ between the RI
functions $P$ and $Q$ ($\omega$ is
[RI_CUTOFF_ATTENUATION](#CP2K_INPUT.FORCE_EVAL.DFT.XC.HF.RI_RS.RI_CUTOFF_ATTENUATION)), and its
inverse is regularized
([REGULARIZATION_RI](#CP2K_INPUT.FORCE_EVAL.DFT.XC.HF.RI_RS.REGULARIZATION_RI)).
$V^\text{x}_{PQ}(\mathbf{q})$ is the matrix of the exchange interaction between $P$ and $Q$: the
Coulomb interaction $1/r$ (`COULOMB`), the short-range interaction
$\text{erfc}(\omega_\text{x} r)/r$ (`SHORTRANGE`) or the mixture
$a/r + b\,\text{erf}(\omega_\text{x} r)/r$ (`MIX_CL`). All three quantities are computed once for
every geometry. They do not depend on the density matrix.

**k-points and cells.** Matrices at k-points and in the cells $\mathbf{R}$ are related by the
Fourier transform

$$
F(\mathbf{k}) = \sum_{\mathbf{R}} e^{i\mathbf{k}\cdot\mathbf{R}}\,F(\mathbf{R})\,, \qquad
F(\mathbf{R}) = \frac{1}{N_k}\sum_{\mathbf{k}} e^{-i\mathbf{k}\cdot\mathbf{R}}\,F(\mathbf{k})\,,
$$

where $\mathbf{R}$ runs over the $N_k$ cells of the Born-von Karman supercell (the supercell that
belongs to the k-point mesh). The second index of a matrix is in the cell $\mathbf{R}$, the first
one in the cell $\mathbf{0}$. This transform gives $V^\text{x}_{\ell\ell'}(\mathbf{R})$ from
$V^\text{x}_{\ell\ell'}(\mathbf{q})$. In every SCF step, the density matrix is taken to the grid
points,

$$
D^\sigma_{\ell\ell'}(\mathbf{k}) = \sum_{\mu\nu} \phi_\mu(\mathbf{k},\mathbf{r}_\ell)\,
P^\sigma_{\mu\nu}(\mathbf{k})\,\phi^*_\nu(\mathbf{k},\mathbf{r}_{\ell'})\,, \qquad
\phi_\mu(\mathbf{k},\mathbf{r}_\ell) = \sum_{\mathbf{R}} e^{i\mathbf{k}\cdot\mathbf{R}}\,
\phi_\mu^{\mathbf{R}}(\mathbf{r}_\ell)\,,
$$

and transformed to $D^\sigma_{\ell\ell'}(\mathbf{R})$ by a fast Fourier transform.

**Exchange matrix.** In the cells $\mathbf{R}$, the exchange between two grid points is a simple
product, $V^\text{x}_{\ell\ell'}(\mathbf{R})\,D^\sigma_{\ell\ell'}(\mathbf{R})$. The sum over the
k-points of the usual formula is thus replaced by two fast Fourier transforms. The exchange matrix
in the AO basis is

$$
K^\sigma_{\mu\nu}(\mathbf{k}) = -\alpha_\text{x} \sum_{\ell\ell'}
\phi^*_\mu(\mathbf{k},\mathbf{r}_\ell)\,
\Big[\sum_{\mathbf{R}} e^{i\mathbf{k}\cdot\mathbf{R}}\,
V^\text{x}_{\ell\ell'}(\mathbf{R})\,D^\sigma_{\ell\ell'}(\mathbf{R})\Big]\,
\phi_\nu(\mathbf{k},\mathbf{r}_{\ell'})\,,
$$

with the fraction $\alpha_\text{x}$ of exchange
([FRACTION](#CP2K_INPUT.FORCE_EVAL.DFT.XC.HF.FRACTION)). $K^\sigma_{\mu\nu}(\mathbf{k})$ is
transformed to the cells $\mathbf{R}$ and added to the Kohn-Sham matrix. An SCF step needs only
matrix multiplications and fast Fourier transforms, and no integrals.

**Exchange energy, forces and stress.** The exchange energy per unit cell is

$$
E_\text{x} = -\frac{\alpha_\text{x}}{2} \sum_\sigma \sum_{\mathbf{R}} \sum_{\ell\ell'}
V^\text{x}_{\ell\ell'}(\mathbf{R})\,\big[D^\sigma_{\ell\ell'}(\mathbf{R})\big]^2
= \frac{1}{2N_k} \sum_{\sigma\mathbf{k}}
\text{Tr}\big[\mathbf{K}^\sigma(\mathbf{k})\,\mathbf{P}^\sigma(\mathbf{k})\big]\,.
$$

$K^\sigma_{\mu\nu}(\mathbf{k})$ is the exact derivative of $E_\text{x}$ with respect to the density
matrix. The forces and the stress tensor are the analytic derivatives of $E_\text{x}$ with respect
to the atomic positions and the cell. The grid points move with their atoms. The formulas above are
written for one spin $\sigma$ (UKS). In a spin-restricted calculation both spins are equal.

The Coulomb singularity at $\mathbf{q}=\mathbf{0}$ is integrated separately. Its coefficient is
proportional to $a+b$, so it vanishes for `SHORTRANGE`. In three dimensions the $1/q^2$ correction
uses the AO overlap. In a slab the $1/|\mathbf{q}|$ correction uses the charges of the fitted pair
densities, as in RI-RS RPA. It enters $\mathbf{V}^\text{x}(\mathbf{0})$ before the RI fit.

In three dimensions with k-points, the long-range part of the interaction, $(a+b)/r$ at large
distances, acts only between nearest periodic images of the Born-von Karman supercell. Where several
images are almost equally far away, CP2K takes a smooth average over them. In insulators, the error
of the exchange energy then decreases exponentially with the number of k-points per direction, down
to the accuracy of the RI fit, and not only as $1/N_k$. The energy of a coarse mesh that contains
the $\Gamma$-point can be farther from the converged value than with the interaction of all images,
because the two errors of the k mesh no longer cancel in part. Short-range exchange (`SHORTRANGE`)
does not need this step.

The $b\,\text{erf}(\omega_\text{x} r)/r$ part also has a finite charge term at
$\mathbf{q}+\mathbf{G}=\mathbf{0}$. It is $-\pi b/(\Omega\,\omega_\text{x}^2)$ for a bulk cell of
volume $\Omega$ and $-2\sqrt{\pi} b/(A\,\omega_\text{x})$ for a slab of area $A$. CP2K evaluates
this term with the AO overlap and retains the integral along the slab normal in the Ewald sum.

The formula for $V^\text{x}_{\ell\ell'}(\mathbf{q})$ is the one of the exchange energy of RI-RS RPA
in CP2K, which keeps the interaction with all periodic images. The formulas for
$D^\sigma_{\ell\ell'}(\mathbf{k})$, $K^\sigma_{\mu\nu}(\mathbf{k})$ and $E_\text{x}$ were derived
for this implementation.

## Simple example (HSE06 for silicon)

The input below computes the HSE06 energy of silicon. It starts from the restart file of a PBE
calculation with the same basis set and k-point mesh. Only the two subsections
[AUTO_RI](#CP2K_INPUT.FORCE_EVAL.DFT.XC.HF.RI_RS.AUTO_RI) and
[GRID_OPTIMIZATION](#CP2K_INPUT.FORCE_EVAL.DFT.XC.HF.RI_RS.GRID_OPTIMIZATION) are needed in
`&RI_RS`: CP2K then builds the RI basis and the RI-RS grid itself. No RI basis set is given in
`&KIND`.

```none
&GLOBAL
  PROJECT Si_HSE06
  RUN_TYPE ENERGY
&END GLOBAL
&FORCE_EVAL
  &DFT
    BASIS_SET_FILE_NAME BASIS_AUG_MOLOPT_GTH
    POTENTIAL_FILE_NAME POTENTIAL_UZH
    SORT_BASIS EXP
    !start from a converged PBE calculation
    WFN_RESTART_FILE_NAME Si_PBE-RESTART.kp
    &KPOINTS
      SCHEME MONKHORST-PACK 7 7 7
    &END KPOINTS
    &MGRID
      CUTOFF 600
      REL_CUTOFF 60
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
      A 0.0000 2.7155 2.7155
      B 2.7155 0.0000 2.7155
      C 2.7155 2.7155 0.0000
    &END CELL
    &COORD
      SCALED
      Si 0.00 0.00 0.00
      Si 0.25 0.25 0.25
    &END COORD
    &KIND Si
      BASIS_SET aug-DZVP-MOLOPT-GTH-q4-tier-1
      POTENTIAL GTH-PBE0-q4
    &END KIND
  &END SUBSYS
&END FORCE_EVAL
```

For PBE0, use `POTENTIAL_TYPE COULOMB` and the PBE functional with `SCALE_X 0.75`. More inputs
(forces, stress, UKS, smearing, spin-orbit coupling, band structure) are in the directory
`tests/QS/regtest-kp-hfx-ri-rs`, inputs with ADMM in `tests/QS/regtest-kp-hfx-ri-rs-admm`.

## Practical advice

- **Start from a converged PBE calculation**
  ([SCF_GUESS RESTART](#CP2K_INPUT.FORCE_EVAL.DFT.SCF.SCF_GUESS)). The RI basis of
  [AUTO_RI](#CP2K_INPUT.FORCE_EVAL.DFT.XC.HF.RI_RS.AUTO_RI) is fitted to the orbitals of the SCF
  guess. The PBE orbitals are already close to the hybrid ones, so the RI basis fits well and the
  SCF needs few steps. Without such a restart file,
  [REBUILD_INTERVAL](#CP2K_INPUT.FORCE_EVAL.DFT.XC.HF.RI_RS.AUTO_RI.REBUILD_INTERVAL) builds the RI
  basis again during the SCF.
- **Size of the RI basis**:
  [RI_AO_RATIO](#CP2K_INPUT.FORCE_EVAL.DFT.XC.HF.RI_RS.AUTO_RI.RI_AO_RATIO) is the number of RI
  functions per AO basis function (default 3). Larger values are more accurate and need more time
  and memory. Compare values such as 2, 3 and 4 until the band gap or the lattice constant is
  converged.
- **Size of the RI-RS grid**:
  [RS_AO_RATIO](#CP2K_INPUT.FORCE_EVAL.DFT.XC.HF.RI_RS.GRID_OPTIMIZATION.RS_AO_RATIO) is the number
  of grid points per AO basis function. The default depends on the basis set (7 to 14) and is 16 for
  forces and stress. More grid points are more accurate and need more time and memory.
- **Interaction**:
  [POTENTIAL_TYPE](#CP2K_INPUT.FORCE_EVAL.DFT.XC.HF.INTERACTION_POTENTIAL.POTENTIAL_TYPE) `COULOMB`
  (Hartree-Fock, PBE0), `SHORTRANGE` (HSE06, with
  [OMEGA](#CP2K_INPUT.FORCE_EVAL.DFT.XC.HF.INTERACTION_POTENTIAL.OMEGA)) and `MIX_CL` (CAM-B3LYP,
  ωB97X, with OMEGA,
  [SCALE_COULOMB](#CP2K_INPUT.FORCE_EVAL.DFT.XC.HF.INTERACTION_POTENTIAL.SCALE_COULOMB) and
  [SCALE_LONGRANGE](#CP2K_INPUT.FORCE_EVAL.DFT.XC.HF.INTERACTION_POTENTIAL.SCALE_LONGRANGE)) are
  implemented. Other interactions stop with an error message.
- **Spin-orbit coupling**: hybrid functionals work with [DFT%SOC](#CP2K_INPUT.FORCE_EVAL.DFT.SOC)
  `METHOD PERTURBATIVE`. `METHOD SELF_CONSISTENT` would need the exchange of all four spin blocks of
  the spinor density matrix and is not implemented.
- **ADMM**: RI-RS HFX works together with [ADMM](./admm) (`ADMM2`, `ADMMQ`, `ADMMP`, `ADMMS`), which
  makes the calculation much faster for large basis sets, also for the band structure
  ([BAND_STRUCTURE](#CP2K_INPUT.FORCE_EVAL.DFT.PRINT.BAND_STRUCTURE)).
- **k-point mesh**. Use a regular mesh for bulk cells (`PERIODIC XYZ`) or slabs (`XY`, `XZ`, `YZ`).
  Any periodic direction can have a single k-point. At $\Gamma$, both `SCHEME GAMMA` and
  `SCHEME MONKHORST-PACK 1 1 1` use the k-point implementation, including forces and stress.
  Omitting [DFT/KPOINTS](#CP2K_INPUT.FORCE_EVAL.DFT.KPOINTS) selects the separate implementation for
  [molecules and large cells](#molecules-and-large-cells-without-k-points).
- **Slabs**. Set the same periodic directions in `CELL` and `DFT/POISSON` and use a suitable Poisson
  solver. For example, use `PERIODIC XY`, `POISSON_SOLVER ANALYTIC` and
  `SCHEME MONKHORST-PACK 6 6 1`. The nonperiodic component must be zero on the SCF mesh and along
  the band path. Forces include the normal component. Analytic stress is available in the periodic
  plane. For a band structure after a single-point $\Gamma$ calculation, specify `SCHEME GAMMA`
  explicitly. With `POTENTIAL_TYPE COULOMB`, check convergence with respect to the in-plane k-point
  mesh. For example, in a Hartree-Fock calculation on CH$_4$ with `SCHEME GAMMA`, the total energy
  differed from the four-center result for the isolated molecule by 1.81 eV in an $8 \times 8$ Å$^2$
  cell and 1.22 eV in a $12 \times 12$ Å$^2$ cell.
- **Integrals** $d_{\ell P}$:
  [D_LP_COMPUTATION](#CP2K_INPUT.FORCE_EVAL.DFT.XC.HF.RI_RS.D_LP_COMPUTATION) selects how they are
  computed. `ANALYTIC` uses analytic three-center integrals with lattice sums, `NUMERIC` integrates
  on a uniform real-space grid. The default `AUTO` estimates the time of both and takes the faster
  one.
- **Several geometries**: a geometry or cell optimization keeps the RI basis and the grid points of
  its first geometry (the grid points move with their atoms). For the points of an equation of
  state, or for a restarted optimization, read the file `<PROJECT>-HF_RI_RS.restart` of the first
  run with [RESTART_FILE_NAME](#CP2K_INPUT.FORCE_EVAL.DFT.XC.HF.RI_RS.RESTART_FILE_NAME). All
  energies then belong to the same RI basis and grid.

## Molecules and large cells without k-points

Without the section [DFT/KPOINTS](#CP2K_INPUT.FORCE_EVAL.DFT.KPOINTS), the cell can be non-periodic
or periodic in one, two or three directions
([PERIODIC](#CP2K_INPUT.FORCE_EVAL.SUBSYS.CELL.PERIODIC)). The exchange matrix of the SCF and the
exchange energy are available, for restricted and unrestricted Kohn-Sham calculations and together
with [ADMM](./admm). Real-time TDDFT at fixed atomic positions (`RUN_TYPE RT_PROPAGATION`) is
implemented as well. Forces and the stress tensor are not implemented yet; CP2K stops if they are
requested. The RI basis, the RI-RS grid and the fit coefficients are those of the
[RI-RS *GW*](../../electronic_structure/band/gw) and of the
[RI-RS RPA](../../post_hartree_fock/rpa-kpoints) without k-points.

### Differences to the k-point formulas

The formulas of the [theory recap](#brief-theory-recap) hold with the single point
$\mathbf{q}=\mathbf{0}$ and $N_k = 1$. All matrices are real (in real-time TDDFT, the real and the
imaginary part of the density matrix are treated one after the other), and in a periodic cell
$\phi_\mu(\mathbf{r}_\ell)$ is the sum of the AO $\mu$ over all cells:

$$
D^\sigma_{\ell\ell'} = \sum_{\mu\nu} \phi_\mu(\mathbf{r}_\ell)\,P^\sigma_{\mu\nu}\,
\phi_\nu(\mathbf{r}_{\ell'})\,, \qquad
K^\sigma_{\mu\nu} = -\alpha_\text{x} \sum_{\ell\ell'} \phi_\mu(\mathbf{r}_\ell)\,
\big[V^\text{x}_{\ell\ell'}\,D^\sigma_{\ell\ell'}\big]\,\phi_\nu(\mathbf{r}_{\ell'})\,, \qquad
E_\text{x} = \frac{1}{2} \sum_\sigma \text{Tr}\big[\mathbf{K}^\sigma\,\mathbf{P}^\sigma\big]\,.
$$

The implementation follows the RI-RS *GW* algorithm for large systems \[[](#Tyagi2026b)\]:

- **Local fit.** The RI functions of an atom are fitted on the grid points in a sphere around this
  atom, so that $Z_{\ell P}$ is a sparse matrix and the fits of different atoms are independent of
  each other. Atoms that are related by a lattice translation of a supercell share one fit. In a
  cell of up to a few hundred atoms, the spheres contain most of the grid points. All atoms are then
  fitted on all grid points with a single factorization of the fit matrix, which is faster. The code
  takes the cheaper of the two by an operation count.
- **Sparse matrices.** $\phi_\mu(\mathbf{r}_\ell)$ and $Z_{\ell P}$ are sparse in a large cell.
  $D^\sigma_{\ell\ell'}$ and $V^\text{x}_{\ell\ell'}$ are never stored as full matrices: they are
  built and multiplied for one batch of grid points $\ell$ after the other. After the set-up of a
  geometry, an SCF step needs only multiplications of sparse matrices and no integrals. The batches
  of $V^\text{x}_{\ell\ell'}$ do not depend on the density matrix and are kept between the SCF steps
  if the memory allows it.
- **RI metric.** Molecules use the truncated Coulomb interaction
  ([CUTOFF_RADIUS_RI](#CP2K_INPUT.FORCE_EVAL.DFT.XC.HF.RI_RS.CUTOFF_RADIUS_RI)), periodic cells
  $\text{erfc}(\omega r)/r$ with the default $\omega = 0.8$ bohr$^{-1}$ (0.3 bohr$^{-1}$ with
  k-points). The shorter range keeps the fit of $Z_{\ell P}$ local, which is what makes large cells
  affordable; with a small RI basis, a smaller value is more accurate and more expensive.
- **Interaction.** Molecules and three-dimensional cells take `COULOMB`, `TRUNCATED`, `SHORTRANGE`
  and `MIX_CL`. Cells that are periodic in one or two directions take `TRUNCATED` and `SHORTRANGE`;
  the full Coulomb interaction (`COULOMB`, `MIX_CL`) stops with an error message there. The
  truncation radius of `TRUNCATED`
  ([CUTOFF_RADIUS](#CP2K_INPUT.FORCE_EVAL.DFT.XC.HF.INTERACTION_POTENTIAL.CUTOFF_RADIUS)) should be
  smaller than half the distance between the lattice planes of the periodic directions; CP2K prints
  a warning otherwise.
- **$\mathbf{G}=\mathbf{0}$ term.** In a three-dimensional cell, the $\mathbf{G}=\mathbf{0}$ term of
  the lattice sum of the exchange interaction is added analytically to $K^\sigma_{\mu\nu}$ and
  $E_\text{x}$ through the overlap matrix, as with k-points. With short-range exchange (HSE06), a
  supercell of $N \times N \times N$ unit cells then gives the energy of the k-point calculation on
  an $N \times N \times N$ mesh that contains the $\Gamma$-point. With long-range exchange
  (Hartree-Fock, PBE0, `MIX_CL`), the two energies differ, because only the calculation with
  k-points restricts the interaction to the nearest periodic image; the difference vanishes for
  large supercells. In a two-dimensional cell, the constant part of the
  $\mathbf{G}_\parallel=\mathbf{0}$ term is added in the same way.

### Example (HSE06 for a silicon supercell)

The input of the [silicon example](#simple-example-hse06-for-silicon) becomes a $\Gamma$-point
calculation of a cubic supercell with 64 atoms by removing the section `&KPOINTS`, reading the
restart file of a PBE calculation of the supercell (`WFN_RESTART_FILE_NAME Si64_PBE-RESTART.wfn`)
and replacing the section `&SUBSYS`; the sections `&XC`, `&HF` and `&RI_RS` stay the same.

```none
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
```

The output lists the size and the computation time of the exchange:

```none
RI-RS HFX: RI-RS grid points                                               5824
RI-RS HFX: RI basis functions                                              2496
RI-RS HFX: set-up of the geometry,                       Execution time   11.4 s
RI-RS HFX: first exchange build,                         Execution time    0.9 s
```

The set-up (RI basis, RI-RS grid and fit coefficients $Z_{\ell P}$) is done once for a geometry. The
SCF converges in 11 steps to the total energy -251.75273 Ha, and the whole calculation takes about
20 s on 32 cores. For a molecule, set `PERIODIC NONE` in the sections
[CELL](#CP2K_INPUT.FORCE_EVAL.SUBSYS.CELL) and [POISSON](#CP2K_INPUT.FORCE_EVAL.DFT.POISSON) (with a
Poisson solver for non-periodic systems). More inputs (molecules, wires, slabs and three-dimensional
cells with all four interactions, UKS, ADMM, RI basis sets from `&KIND`) are in the directory
`tests/QS/regtest-hfx-ri-rs-gamma`.

### Practical advice without k-points

The advice on the SCF guess, on `RI_AO_RATIO` and on `RS_AO_RATIO` of the
[section above](#practical-advice) also holds without k-points. In addition:

- **RI basis and grid**: instead of [AUTO_RI](#CP2K_INPUT.FORCE_EVAL.DFT.XC.HF.RI_RS.AUTO_RI), an RI
  basis set can be given in `&KIND` (`BASIS_SET RI_AUX ...`), and instead of
  [GRID_OPTIMIZATION](#CP2K_INPUT.FORCE_EVAL.DFT.XC.HF.RI_RS.GRID_OPTIMIZATION) (default
  `RS_AO_RATIO 7`) a tabulated grid
  ([GRID_SELECT](#CP2K_INPUT.FORCE_EVAL.DFT.XC.HF.RI_RS.GRID_SELECT), elements up to Kr). For the
  silicon example, the tabulated grid (`GRID_SELECT 1`, 27904 instead of 5824 grid points) changes
  the total energy by 0.3 mHa (4 µHa per atom) and takes about five times longer.
- **ADMM**: `RI_AO_RATIO` then counts the RI functions per function of the ADMM basis set. Small
  ADMM basis sets such as `cFIT3` need a larger value, about 8.
- **Size of the cell**: the supercell replaces the k-point mesh and is a convergence parameter.
- **Accuracy**: for silicon, diamond and LiF, the $3 \times 3 \times 3$ supercell and the k-point
  calculation on the $3 \times 3 \times 3$ mesh agree within $5\cdot10^{-7}$ Ha per unit cell in the
  total energy (HSE06, `RI_AO_RATIO 3`). Such a comparison needs the same
  [TIKHONOV](#CP2K_INPUT.FORCE_EVAL.DFT.XC.HF.RI_RS.TIKHONOV),
  [REGULARIZATION_RI](#CP2K_INPUT.FORCE_EVAL.DFT.XC.HF.RI_RS.REGULARIZATION_RI) and
  `RI_CUTOFF_ATTENUATION` in both inputs (the defaults differ), `D_LP_COMPUTATION ANALYTIC`, the
  same `AUTO_RI` settings and a plane-wave cutoff that gives commensurate grids in the unit cell and
  in the supercell. Against the four-center exchange of the same cell, the total energy of a
  $4 \times 4$ supercell of a hexagonal boron nitride monolayer (32 atoms) differs by 1.4 mHa
  (truncated interaction, 4 Å) and 0.9 mHa (short-range interaction, $\omega_\text{x} = 0.3$) with
  `RI_AO_RATIO 3`, and by less than 1 mHa with `RI_AO_RATIO 4` and 5.
- **Computation time**: most of the time goes into the set-up of a geometry (grid optimization,
  $Z_{\ell P}$, inverse of the RI metric); the exchange builds after the first one only multiply
  sparse matrices. The matrices of the RI basis are dense and need $O(N_\text{RI}^3)$ operations,
  which dominate beyond about $10^4$ RI functions. If their multiplications are slow there
  (`parallel_gemm` in the timing report), try
  [TYPE_OF_MATRIX_MULTIPLICATION](#CP2K_INPUT.GLOBAL.FM.TYPE_OF_MATRIX_MULTIPLICATION) `SCALAPACK`.
  For a molecular liquid with a small ADMM basis set, the four-center exchange is faster than RI-RS;
  RI-RS is faster without ADMM and for dense solids.
- **Parallelization and memory**: the sparse-matrix multiplications run best with few OpenMP threads
  per MPI process (2 to 4). The batches of $V^\text{x}_{\ell\ell'}$ are kept between the SCF steps
  if they need at most half of the available memory, and they are built again in every SCF step
  otherwise. With [PRINT_LEVEL](#CP2K_INPUT.GLOBAL.PRINT_LEVEL) `MEDIUM`, the output lists the
  number of kept batches and their memory per MPI process.

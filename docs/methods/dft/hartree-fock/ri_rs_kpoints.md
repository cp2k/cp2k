# HFX with RI-RS and k-Points

The section [HF/RI_RS](#CP2K_INPUT.FORCE_EVAL.DFT.XC.HF.RI_RS) computes the Hartree-Fock exchange
(HFX) of hybrid functionals such as PBE0 and HSE06 in calculations with k-point sampling. It uses
the real-space resolution of the identity (RI-RS) \[[](#Duchemin2019), [](#Duchemin2021)\], the same
technique as the [*GW* band structures with k-points](../../electronic_structure/band/gw). The
exchange matrix of the SCF, the energy, the forces, the stress tensor and the band structure are
available. Without k-points, the same section computes the exchange of molecules and of large cells
at the $\Gamma$-point, see [HFX with RI-RS for molecules and large cells](./ri_rs_gamma).

## Application domain

RI-RS HFX is made for small unit cells with dense k-point meshes and diffuse basis sets, for example
the augmented basis sets `aug-DZVP-MOLOPT-GTH-qN-tier-1` and `aug-TZVP-MOLOPT-GTH-qN-tier-1` of the
file `BASIS_AUG_MOLOPT_GTH`. For such calculations it needs far less memory than
[RI-HFX with k-points](./ri_kpoints) \[[](#Bussy2024)\]. It also works with the full Coulomb
interaction (`POTENTIAL_TYPE COULOMB`); no truncation radius has to be chosen.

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
to the atomic positions and the cell; the grid points move with their atoms. For `COULOMB`, the
interaction diverges as $1/q^2$ for $\mathbf{q} \to \mathbf{0}$. This term is left out of the sum
over the mesh and added analytically to $E_\text{x}$ and $K^\sigma_{\mu\nu}(\mathbf{k})$. For
`MIX_CL`, the term is $a + b$ times the one of `COULOMB`; for `SHORTRANGE`, there is no such term.
The long-range part $b\,\text{erf}(\omega_\text{x} r)/r$ (also in `SHORTRANGE`, where $a = 1$,
$b = -1$) has the finite value $-\pi b/(\Omega\,\omega_\text{x}^2)$ at $\mathbf{q} + \mathbf{G} =
\mathbf{0}$ ($\Omega$: cell volume). It is also left out of the sum and added analytically, since it
would make the RI Coulomb matrix at $\mathbf{q} = \mathbf{0}$ indefinite for $b > 0$. The formulas
are written for one spin $\sigma$ (UKS); in a spin-restricted calculation both spins are equal.

The formula for $V^\text{x}_{\ell\ell'}(\mathbf{q})$ is the one of the exchange energy of RI-RS RPA
in CP2K. The formulas for $D^\sigma_{\ell\ell'}(\mathbf{k})$, $K^\sigma_{\mu\nu}(\mathbf{k})$ and
$E_\text{x}$ were derived for this implementation.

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
- **k-point mesh**: at least 2 k-points along every direction are needed, for example
  `SCHEME MONKHORST-PACK 2 2 2`, and the cell has to be periodic in all three directions. A
  calculation at the $\Gamma$-point alone is run without the section
  [DFT/KPOINTS](#CP2K_INPUT.FORCE_EVAL.DFT.KPOINTS), see
  [HFX with RI-RS for molecules and large cells](./ri_rs_gamma).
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

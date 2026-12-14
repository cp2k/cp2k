# HFX with ADMM

The auxiliary density matrix method ({term}`ADMM`) reduces the cost of Hartree-Fock exchange in
hybrid DFT calculations by projecting the density matrix from the primary orbital basis onto a
smaller auxiliary basis. CP2K evaluates exact exchange in the auxiliary basis and adds a correction
term for the difference between the primary and auxiliary exchange descriptions.

ADMM is most useful when exact exchange is the bottleneck, especially with larger or more diffuse
Gaussian basis sets. It is commonly used for hybrid DFT, and the ADMM2 variant is also supported by
several post-SCF methods that reuse exact-exchange machinery.

## Basic Setup

An ADMM calculation needs three pieces of input:

- a hybrid functional or another setup that evaluates Hartree-Fock exchange,
- an auxiliary basis set for each atomic kind, specified with `BASIS_SET AUX_FIT`,
- an [AUXILIARY_DENSITY_MATRIX_METHOD](#CP2K_INPUT.FORCE_EVAL.DFT.AUXILIARY_DENSITY_MATRIX_METHOD)
  section that selects the ADMM variant and correction functional.

For example:

```text
&DFT
  BASIS_SET_FILE_NAME BASIS_MOLOPT_UZH
  BASIS_SET_FILE_NAME BASIS_ADMM_UZH
  POTENTIAL_FILE_NAME POTENTIAL_UZH
  &AUXILIARY_DENSITY_MATRIX_METHOD
    ADMM_TYPE ADMMS
    EXCH_CORRECTION_FUNC PBEX
  &END AUXILIARY_DENSITY_MATRIX_METHOD
  &XC
    &XC_FUNCTIONAL PBE
    &END XC_FUNCTIONAL
    &HF
      FRACTION 0.25
    &END HF
  &END XC
&END DFT

&SUBSYS
  &KIND O
    BASIS_SET ccGRB-D-q6
    BASIS_SET AUX_FIT admm-dz-q6
    POTENTIAL GTH-HYB-q6
  &END KIND
&END SUBSYS
```

## Choosing the Auxiliary Basis

The auxiliary basis should be chosen for the primary basis family and for the intended accuracy. For
MOLOPT-style calculations, the `BASIS_ADMM_MOLOPT` family provides compact auxiliary bases. The
newer UZH basis-set collection includes `BASIS_ADMM_UZH` and related basis files for correlation
consistent setups. All-electron calculations can use all-electron auxiliary basis sets when
available.

The auxiliary basis is part of the approximation. A too small auxiliary basis can make the exchange
correction large and reduce accuracy; a too large one gives back less speedup. For production work,
test at least one larger auxiliary basis or compare against a smaller reference system without ADMM.

## Choosing the ADMM Variant

[ADMM_TYPE](#CP2K_INPUT.FORCE_EVAL.DFT.AUXILIARY_DENSITY_MATRIX_METHOD.ADMM_TYPE) is a shortcut that
sets the projection, purification, and scaling options consistently. `ADMM1` and `ADMM2` are the
original variants, while `ADMMS`, `ADMMP`, and `ADMMQ` use additional models introduced later.
`ADMM2` is often the most broadly supported variant for workflows beyond ground-state hybrid DFT.

The
[EXCH_CORRECTION_FUNC](#CP2K_INPUT.FORCE_EVAL.DFT.AUXILIARY_DENSITY_MATRIX_METHOD.EXCH_CORRECTION_FUNC)
keyword selects the exchange functional used for the ADMM correction. It should be chosen
consistently with the exchange part of the main exchange-correlation setup; `PBEX` is a common
choice for PBE-based hybrid calculations.

## K-Point Calculations

Four-center HFX with ADMM supports GPW and GAPW, RKS and collinear UKS, and analytical forces and
stress. It requires Libint, `PERIODIC XYZ`, automatic HFX image shells, and a single `&HF` section
with `POTENTIAL_TYPE TRUNCATED` or `SHORTRANGE`. For ADMM, select `METHOD BASIS_PROJECTION` with
purification `NONE`, and leave charge constraints disabled.

Regular `GAMMA`, `MONKHORST-PACK`, and `MACDONALD` meshes closed under time reversal are supported,
including half-grid shifts, full grids, and time-reversal reduction. The following fragment can be
merged into an existing hybrid input. Choose and converge `CUTOFF_RADIUS` for the cell and k-point
mesh.

```text
&DFT
  &AUXILIARY_DENSITY_MATRIX_METHOD
    METHOD BASIS_PROJECTION
    ADMM_PURIFICATION_METHOD NONE
  &END AUXILIARY_DENSITY_MATRIX_METHOD
  &KPOINTS
    SCHEME MONKHORST-PACK 4 4 4
    WAVEFUNCTIONS COMPLEX
  &END KPOINTS
  &XC
    &HF
      FRACTION 0.25
      &INTERACTION_POTENTIAL
        POTENTIAL_TYPE TRUNCATED
        CUTOFF_RADIUS 6.0
      &END INTERACTION_POTENTIAL
    &END HF
  &END XC
&END DFT
```

Exchange is assembled from real-space image density matrices using screened periodic integrals.
`HF%MEMORY%MAX_MEMORY` sets the per-MPI-rank memory budget for scalar ERI caching. Integrals that do
not fit are evaluated directly. Forces and stress use derivatives evaluated on demand, and geometry
changes rebuild the screening data and cache.

`EPS_SCHWARZ` controls scalar integral screening. For four-center exchange with k-points,
`EPS_SCHWARZ_FORCES` defaults to `EPS_SCHWARZ`. Small derivatives from many periodic images can add
up in the stress tensor. Check convergence of the stress with respect to both thresholds before
optimizing a cell. With `SCREEN_P_FORCES TRUE` (the default), the screening bounds include the
current spin-resolved image densities before Libint evaluates derivatives. Scalar ERIs can be reused
as the density changes during SCF.

For `SHORTRANGE`, `CUTOFF_RADIUS` sets the screening range between Gaussian products. The spatial
test includes the extent of each product. An explicit range gives energy, forces and stress the same
product extents, using the tighter of the two Schwarz thresholds.

````{tip}
Always prefer pure OpenMP for this implementation, using `cp2k.ssmp` or a single MPI rank with
`cp2k.psmp`. MPI scaling is currently limited by load imbalance and replicated data handling. For
very dense k-point meshes, select ScaLAPACK matrix multiplication to avoid COSMA overhead from many
small matrix products, even with a single MPI rank.

```text
&GLOBAL
  &FM
    TYPE_OF_MATRIX_MULTIPLICATION SCALAPACK
  &END FM
&END GLOBAL
```
````

## Practical Checks

When using ADMM:

- keep the same primary basis and potential convergence checks that would be used without ADMM,
- check the sensitivity to the auxiliary basis size,
- compare total energies, forces, or target properties against a non-ADMM reference for a small
  representative system,
- remember that ADMM accelerates the exchange calculation but does not replace convergence of the
  primary Gaussian basis, real-space grid, or SCF thresholds.

## See Also

- [](#Guidon2009)
- [](#Guidon2010)
- [](#Merlot2014)
- [](#Iannuzzi2026)

```{youtube} snG4fbpI0_g
---
url_parameters: ?start=1673
align: center
privacy_mode:
---
```

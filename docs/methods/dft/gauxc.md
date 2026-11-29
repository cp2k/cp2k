# GauXC

[GauXC](https://github.com/wavefunction91/GauXC) provides an external exchange-correlation (XC)
integrator for Quickstep. It can evaluate selected conventional functionals and GauXC Skala models
through the [GAUXC](#CP2K_INPUT.FORCE_EVAL.DFT.XC.XC_FUNCTIONAL.GAUXC) section or the
[SKALA_NATIVE](#CP2K_INPUT.FORCE_EVAL.DFT.XC.XC_FUNCTIONAL.SKALA_NATIVE) section.

The CP2K interface provides two separate, mutually exclusive XC functional sections:

- `GAUXC` evaluates functionals through GauXC's atom-centered molecular quadrature. It is intended
  primarily for isolated calculations.
- `SKALA_NATIVE` evaluates SKALA TorchScript models with CP2K's own GPW/GAPW real-space-grid
  machinery. It has a different support scope and keyword set.

Keywords from one section are not accepted by the other. In particular, all native-grid controls
(`USE_GPU`, `ATOM_PARTITION`, `LAYOUT`, `GAPW_*`, and the model precision/chunking controls) belong
to `SKALA_NATIVE`, while `GRID`, `PRUNING_SCHEME`, `RADIAL_QUADRATURE`, `LB_EXECUTION_SPACE`,
`INT_EXECUTION_SPACE`, `LWD_KERNEL`, and `SKALA_RUNTIME` belong to `GAUXC`. Both sections use the
same `USE_GPU` keyword to select GPU or host execution.

## Choosing between GAUXC and SKALA_NATIVE

For **non-periodic (isolated) systems**, use `&GAUXC` with `MODEL SKALA` as the default SKALA path.
GauXC's molecular quadrature is the established implementation for isolated calculations and is
generally the more accurate and cheaper choice there; it avoids the native real-space-grid
interpolation, cutoff, and periodic-image machinery.

For **compact periodic systems**, use `&SKALA_NATIVE`. The `GAUXC` molecular path cannot represent
compact periodic quadrature: its periodic mode is restricted to isolated-cell reference calculations
via `PERIODIC_REFERENCE`, and it does not provide periodic neighbour-cell AO blocks, periodic
k-points, or a periodic stress tensor. `SKALA_NATIVE` supports selected periodic GPW/GAPW cases,
including k-points and analytical stress.

Both paths evaluate the same SKALA model but with different numerical representations. Accuracy and
cost should still be checked for the target system: converge `GRID`/`PRUNING_SCHEME` for `GAUXC`,
and `ATOM_PARTITION`/`LAYOUT` plus the CP2K grid cutoffs for `SKALA_NATIVE`.

## Basic Input

GauXC is selected as the only XC functional in the
[XC_FUNCTIONAL](#CP2K_INPUT.FORCE_EVAL.DFT.XC.XC_FUNCTIONAL) section. The following fragment selects
a conventional functional evaluated by GauXC:

```text
&XC
  &XC_FUNCTIONAL
    &GAUXC
      FUNCTIONAL PBE
    &END GAUXC
  &END XC_FUNCTIONAL
&END XC
```

A non-`NONE` model selects a GauXC Skala model. The model can be a `.fun` file or an installed model
name. The underlying functional is optional in this case and defaults to `PBE`:

```text
&XC
  &XC_FUNCTIONAL
    &GAUXC
      MODEL path/to/model.fun
    &END GAUXC
  &END XC_FUNCTIONAL
&END XC
```

The `.fun` format and available model checkpoints are defined by GauXC rather than CP2K. `.fun`
files use TorchScript serialization. The official Skala 1.1 Rev1 checkpoints can be downloaded
together with GauXC in the toolchain, or from Hugging Face with the `hf` command provided by the
`huggingface_hub` package:

```bash
hf download microsoft/skala-1.1 skala-1.1-rev1.fun --local-dir .
hf download microsoft/skala-1.1 skala-1.1-rev1-cuda.fun --local-dir .
```

Select a downloaded checkpoint explicitly with `MODEL ./skala-1.1-rev1.fun`. Alternatively, set
`SKALA_MODEL` to the CPU checkpoint and use `MODEL SKALA` for host execution. For GPU execution, set
`SKALA_CUDA_MODEL` to the CUDA checkpoint. CP2K falls back to `SKALA_MODEL` for compatibility with
existing configurations where that variable already points to a device-compatible checkpoint; the
CPU checkpoint itself is not device-compatible. For the model interface and available checkpoints,
consult
[GauXC/Skala model documentation](https://microsoft.github.io/skala/gauxc/c-library.html#download-checkpoint-from-huggingface)
and obtain `.fun` files only from trusted sources.

`USE_GPU` selects the default GPU or host execution:

- `AUTO` (default) uses the GPU when CP2K and GauXC are built with CUDA support. It aborts if the
  build selects the GPU but no usable device is found.
- `HOST` forces host-only execution.
- `GPU` requires a usable GPU and aborts if none is found.

Some feature combinations are currently host-only in the GauXC device backend:
`MODEL_GRADIENT_RUNTIME SELF` analytical gradients, CDFT with multiple Skala runtimes, and
`PSEUDOPOTENTIAL_GAPW_REPRESENTATION PAW_ONE_CENTER_SPLIT`. Set `USE_GPU HOST` for these until the
device backend covers them.

`LB_EXECUTION_SPACE` and `INT_EXECUTION_SPACE` select where GauXC performs the load balancing and
the quadrature integration. Unless set explicitly, both follow `USE_GPU` (`DEVICE` when GPU
execution is selected, otherwise `HOST`). A device runtime is created whenever **either** of them is
`DEVICE`. If the CUDA device or a CUDA-enabled GauXC/LibTorch is not available, a `DEVICE` request
aborts instead of silently falling back to the host. CP2K prints the resolved spaces and runtime
once: `GAUXC| Execution spaces: LB ..., INT ..., runtime DEVICE|HOST`.

### Device and GPU Controls

`USE_GPU` is the master GPU/host selector described above. `USE_GPU HOST` rejects an explicit
`LB_EXECUTION_SPACE DEVICE` or `INT_EXECUTION_SPACE DEVICE`.

`DEVICE_RUNTIME_FILL_FRACTION` (default `0.1`) sets the fraction of currently available GPU memory
that a GauXC device runtime preallocates. It is used whenever `LB_EXECUTION_SPACE` or
`INT_EXECUTION_SPACE` is `DEVICE`. Smaller values leave more memory for the Skala Torch model and
other GPU work; larger values can reduce allocator churn but may exhaust the device.

`BATCH_SIZE` (default `512`) controls how many quadrature points GauXC processes per integrator
batch. Larger batches reduce kernel-launch overhead but increase device memory use.

`LWD_KERNEL` selects the local-work driver used by the integrator. `AUTO` (default) resolves to
`SCHEME1-CUTLASS` for `MODEL SKALA` with `INT_EXECUTION_SPACE DEVICE` when GauXC was built with
CUTLASS support, and otherwise leaves the choice to GauXC. `DEFAULT` always uses GauXC's default.
`SCHEME1-CUTLASS` forces the CUTLASS grouped local-potential update.

`MODEL_ATOM_CHUNK_SIZE` (see below) controls atom-blocked Torch inference and therefore also device
memory use. `SKALA_RUNTIME` and `MODEL_GRADIENT_RUNTIME` select MPI or rank-replicated runtimes;
replicated runtimes duplicate the model state on every rank, which matters for GPU memory.
`FORCE_NUMERICAL_GRADIENT` performs six full XC energy evaluations per atom, each of which runs on
the device when the integrator is on the device.

The molecular-quadrature Skala path defaults to `GRID SUPERFINE` and `PRUNING_SCHEME UNPRUNED`
unless these settings are provided explicitly. These settings are recommended for force checks;
coarser grids are accuracy settings and should be converged for the target calculation.

## Molecular-Quadrature Path

The default path uses GauXC's molecular quadrature. It is the established interface for isolated
Quickstep calculations, including energy, XC potential, and nuclear-gradient calculations within its
supported scope.

### Periodic Reference Calculations

Periodic inputs are not a compact periodic GauXC implementation. To use the molecular path in a
periodic input as an isolated-cell reference calculation, explicitly set `PERIODIC_REFERENCE` to
`T`:

```text
&GAUXC
  PERIODIC_REFERENCE T
&END GAUXC
```

This reference path is restricted to all of the following:

- `PERIODIC XYZ`;
- Gamma-point calculations with one AO image;
- `METHOD GPW` with GTH pseudopotentials.

It uses a molecular quadrature and must not be used to validate compact periodic materials. Periodic
neighbor-cell AO blocks, k-points, compact-cell quadrature, and periodic stress tensors require a
dedicated periodic GauXC interface.

### Skala Runtime Controls

`MODEL_ATOM_CHUNK_SIZE` controls atom-blocked Torch inference. A positive value selects the number
of atoms per block, zero disables chunking, and the default lets GauXC or the
`GAUXC_ONEDFT_ATOM_CHUNK_SIZE` environment variable choose the policy.

For MPI calculations, `SKALA_RUNTIME` controls the communicator used for Skala energy and potential
evaluation. `AUTO` uses the force-evaluation communicator for closed-shell calculations and a
replicated rank-local runtime for open-shell calculations. The corresponding
`MODEL_GRADIENT_RUNTIME AUTO` uses distributed analytical gradients when energy/VXC uses MPI and the
GauXC OneDFT gradient fix from [PR #222](https://github.com/wavefunction91/GauXC/pull/222) is
verified at build time. Otherwise it retains rank-local gradients. `SELF` explicitly keeps the
rank-local gradient route. `MPI` requires verified support and an MPI energy/VXC runtime; an
incompatible request is rejected, not silently downgraded. The open-shell `SKALA_RUNTIME AUTO`
safeguard is unchanged.

The toolchain pins GauXC commit `2c236c4ac9133dc70a7d668af5750eb6017a2aa4` and exports
`GAUXC_HAS_ONEDFT_GRADIENT_FIX` in its CMake package. GauXC's package version alone does not
identify this fix. Unmarked external installations retain the legacy high-angular-momentum and MPI
safeguards. Analytical high-angular-momentum and distributed OneDFT gradients require a GauXC
package that advertises this capability.

### GAPW Density Representations

Conventional GauXC with `METHOD GAPW` requires all-electron potentials. Skala models additionally
support pseudopotential GAPW calculations. `PSEUDOPOTENTIAL_GAPW_REPRESENTATION` selects their
density representation explicitly:

- `DIRECT_VALENCE` is the default. It evaluates the model on the direct valence density and is the
  GPW-like route for GTH/ECP kinds, irrespective of the kind's `GPW_TYPE` setting.
- `PAW_ONE_CENTER` reconstructs density, density gradient, and kinetic-energy density as smooth plus
  hard minus soft before Skala evaluation. Forming the nonlinear features after this sum retains all
  15 pairwise cross terms among the six smooth, hard, and soft spin-gradient components. Fourteen
  are additional to the smooth-density baseline. The same construction also retains the non-local
  couplings.
- `PAW_ONE_CENTER_SPLIT` keeps the legacy separately evaluated smooth plus hard-minus-soft energy as
  an explicit diagnostic. This expression is exact for semilocal GAPW XC but is not a mathematical
  identity for the non-local Skala model.
- `CP2K_DEFAULT` recovers the representation implied by the pre-existing `GPW_TYPE`, basis, and
  `FORCE_PAW` kind settings.

The selector applies only to pseudopotential GAPW kinds. All-electron `METHOD GAPW` retains its
all-electron AO density representation, and `METHOD GAPW_XC` selects CP2K's `rho_xc` density before
the corresponding one-center reconstruction. Mixed all-electron and pseudopotential systems use the
same selector without additional mixed-system input: all-electron kinds contribute their one-center
primitive fields, while each pseudopotential kind follows `DIRECT_VALENCE`, `PAW_ONE_CENTER`, or the
legacy `CP2K_DEFAULT` rule.

The same `PSEUDOPOTENTIAL_GAPW_REPRESENTATION` keyword is available in both `GAUXC` and
`SKALA_NATIVE`. In `GAUXC` it controls the molecular one-center correction; in `SKALA_NATIVE` it
controls the native GAPW primitive-field reconstruction before the TorchScript model is evaluated.

`GAPW_DENSITY_PARTITION` controls the legacy one-center diagnostic; its default, `HARD_MINUS_SOFT`,
follows the CP2K GAPW XC construction. `HARD_ONLY`, `SOFT_ONLY`, and `NONE` are diagnostic choices.
The similarly named `ATOM_PARTITION` controls a native-grid atom partition and does not affect GauXC
molecular quadrature.

The one-center representation inherits the kind-dependent `RADIAL_GRID`, `LEBEDEV_GRID`, and
`HARD_EXP_RADIUS` controls, and established tighter settings should not be reduced for a Skala
calculation. `GAPW_ACCURATE_XCINT` keeps its normal role for classical GAPW XC, `CP2K_DEFAULT`, and
the split diagnostic. The combined `PAW_ONE_CENTER` Skala term instead uses its common reconstructed
quadrature and is independent of the legacy accurate-XCINT hard/soft weights and their derivatives.

The reconstructed expression conserves the electron number at the density-representation level. Its
numerical integral on the finite radial/Lebedev quadrature retains the usual molecular-grid error
and converges with the kind-dependent grid settings. CP2K does not rescale the density to force an
exact numerical integral: a density-dependent rescaling would modify the Skala functional and would
require additional VXC, force, and virial derivatives. `DIAGNOSTICS T` prints the atom-composite
electron integral for convergence checks.

Molecular Skala forces are available for these GAPW and GAPW_XC cases. The direct molecular GauXC
route uses analytical XC nuclear gradients, including g functions, when the OneDFT gradient fix is
verified. Unknown/older GauXC installations retain the central finite-difference fallback for
GAPW/GAPW_XC bases beyond f shells. The separate conventional-functional high-l fallback is
unchanged by the OneDFT fix. `FORCE_NUMERICAL_GRADIENT T` explicitly selects finite differences for
diagnostics, including low-l and GPW cases. It uses a displacement of `1.0E-4` bohr at fixed AO
density and costs six XC energy evaluations per atom, not six additional SCFs. It does not change
`SKALA_NATIVE` or the CP2K one-center contribution. The selected molecular gradient method and
runtime are printed when a gradient cache is initialized. The `PAW_ONE_CENTER` representation
instead propagates the Skala feature adjoint analytically through the CP2K smooth-field
interpolation, one-center reconstruction, atom partition, and NLCC center coordinates.
`MOLECULAR_VIRIAL` is a finite-system diagnostic constructed from the nuclear gradients; it is not a
periodic stress tensor.

Direct molecular GauXC evaluation with NLCC pseudopotentials is not supported because GauXC does not
receive the frozen-core density and its derivatives. Molecular pseudopotential GAPW with
`PAW_ONE_CENTER` is a separate, supported route: CP2K evaluates the NLCC density and gradient on the
same atom-centered composite quadrature, adds them to the reconstructed primitive fields before
Skala constructs its features, and differentiates the core and grid-center coordinates analytically.
The kinetic-energy density remains valence-only. Non-local `VDW_POTENTIAL` corrections,
higher-XC-derivative response and kernel properties, and real-time propagation remain unsupported
through GauXC.

## CP2K-Native SKALA Path

Selecting `SKALA_NATIVE` bypasses GauXC's molecular quadrature and evaluates a SKALA TorchScript
model from CP2K's GPW/GAPW real-space grid. It is an experimental path for energy, XC potential, and
nuclear-gradient/stress calculations and must be the only XC functional. Unlike the molecular path,
it can cover selected isolated and periodic GPW/GAPW calculations, including k-point density
matrices.

A minimal native input is:

```text
&XC
  &XC_FUNCTIONAL
    &SKALA_NATIVE
      MODEL SKALA
      DIAGNOSTICS T
    &END SKALA_NATIVE
  &END XC_FUNCTIONAL
&END XC
```

`MODEL` selects the TorchScript checkpoint. `MODEL SKALA` resolves the installed model from
`SKALA_MODEL` on the host path and from `SKALA_CUDA_MODEL` when GPU execution is selected (AUTO on a
CUDA build or DEVICE). The CUDA variant is required in that case; there is no automatic host-model
fallback. An explicit `.fun` path in `MODEL` overrides both environment variables.

`MODEL_FP64` (default `T`) promotes float32 numerical state and explicit floating-point casts in the
TorchScript model to double precision while retaining the trained parameter values exactly. This
improves SCF and geometry-derivative consistency for mixed-precision exports, but fp64 arithmetic is
much slower than fp32 on most GPUs. Set `MODEL_FP64 F` to retain the export's native precision when
validating the corresponding accuracy/performance trade-off.

`DIAGNOSTICS T` prints the electron count, spin moment, and summed grid weights of the feature block
supplied to Torch. This is useful when validating a model or a periodic setup.

### CPU, CUDA, and MPI

The `SKALA_NATIVE` implementation supports both CPU and CUDA TorchScript evaluation, including
k-point calculations. GPU execution is controlled by the same `USE_GPU` keyword:

```text
&SKALA_NATIVE
  MODEL SKALA
  USE_GPU GPU
&END SKALA_NATIVE
```

`USE_GPU AUTO` (default) uses the GPU when CP2K is built with a CUDA-enabled LibTorch and aborts if
no usable device is found. `HOST` forces CPU execution. `GPU` requires a usable GPU and aborts
otherwise. With GPU execution the model path is resolved from `SKALA_CUDA_MODEL`; with HOST it is
resolved from `SKALA_MODEL`.

The GPU is selected by CP2K's offload device policy, i.e. the same rank-to-device mapping used by
DBCSR, the grid library, and ELPA. Define `CUDA_VISIBLE_DEVICES` per rank when a custom mapping is
needed. There is no separate SKALA device keyword, so SKALA cannot move other GPU components to a
different device.

`ATOM_CHUNKS` (default `T`) distributes the model evaluation in atom blocks for MPI calculations and
can reduce peak CUDA memory. `ATOM_CHUNK_MAX_ROWS` (default `-1`, automatic padded-row cap) further
limits the number of padded atom-grid rows handled by one Torch call when needed. This accounts for
the rectangular padding required by unequal atomic grid sizes. Atomic blocks are never divided, so a
single block can exceed this limit. For `ATOM_COMPOSITE`, the split follows the independent atom
dimension of Skala and is therefore also used for analytical force and stress evaluations; the full
input adjoints are accumulated before CP2K applies the interpolation, partition, and one-center
derivatives.

For the molecular `PAW_ONE_CENTER` representation, each rank assembles only its owned atoms and the
radial hard/soft fields are replicated once per kind for cross-atom overlap. Every active rank
evaluates its complete local atom blocks and the rank-local Skala energies are summed. Feature
adjoints remain on the owning rank, while the smooth plane-wave interpolation adjoint is summed
globally. Skala 1.1 retains an independent atom dimension through its non-local layers, so this
decomposition is exact. With CUDA and automatic device selection, MPI-local ranks execute their atom
blocks on distinct visible GPUs.

### Atom and GAPW Density Partitions

`ATOM_PARTITION` assigns native-grid rows to atomic feature blocks. `SMOOTH`, the default, uses a
differentiable Becke-like partition. `HARD` assigns each point to its nearest periodic atom and is
intended for legacy energy/VXC checks. Force and stress calculations use the smooth partition
internally because derivatives of the partition weights contribute to the Skala response.

`GAPW_DENSITY_PARTITION` is independent of that spatial atom partition. It selects the one-center
primitive-field term for PAW-like `METHOD GAPW` and `METHOD GAPW_XC` calculations.
`HARD_MINUS_SOFT`, the default, adds the hard-minus-soft density, density gradient, and
kinetic-energy density to the smooth fields before the single nonlinear Skala evaluation.
`HARD_ONLY`, `SOFT_ONLY`, and `NONE` are diagnostic variants. `DIRECT_VALENCE` uses the
valence-density route irrespective of `GPW_TYPE`; the legacy `CP2K_DEFAULT` representation may infer
that route from the kind settings.

For native Skala, `LAYOUT` selects the grid on which the combined primitive fields are formed.
`ATOM_COMPOSITE`, the default, interpolates the smooth field to GAPW radial/Lebedev grids and adds
the hard-minus-soft fields there before constructing the nonlinear Skala features. In periodic
cells, compact Becke seeds with equivalent translated neighbor environments assign the outer energy
quadrature. Their normalization includes all images with nonzero compact support, so the atom-image
weights sum to one. The model's Gaussian descriptor convolutions instead use the unpartitioned
radial/Lebedev weights and the periodic fields on the complete target-atom grid. A grid point of one
atom that is close to the nucleus of another GAPW atom, or of a periodic image of the same atom, is
damped in these convolutions: at a nucleus ∇ρ = 0, so the Skala feature ln(|∇ρ|² + 10⁻⁵) is singular
there, and a grid point at distance d from the nucleus would add a term ∝ ln d to the energy and ∝
1/d to forces and stress. The damping t³(10 − 15t + 6t²), t = d/(1.5 r_w) < 1, acts within 1.5 r_w
of the nucleus, where r_w = (3w/(4π))^(1/3) is the radius of the sphere with the volume of the
quadrature weight w of the grid point; the damped volume vanishes with finer radial and Lebedev
grids. The factor 1.5 is the only parameter of the damping (internal, no input keyword); the
coefficients 10, 15, 6 follow from damping ∝ t³ for t → 0 and from damping = 1 with vanishing first
and second derivative at t = 1. A self-image window would truncate those convolutions at a
cell-dependent distance and is not applied. Radial/angular quadrature and the periodic energy
partition still require convergence. `COMMON_GRID` reconstructs the same fields on the regular grid
and is retained as a cutoff-sensitive diagnostic reference. At matched cutoff, complete atom blocks
are both substantially closer to the corresponding non-periodic atom-composite limit and much less
expensive than resolving all hard-minus-soft detail on one global periodic grid. This selector does
not change the physical density representation: all-electron GAPW, pseudopotential `DIRECT_VALENCE`,
and pseudopotential `PAW_ONE_CENTER` retain their respective semantics on either layout. It also
does not affect molecular GauXC quadrature. Molecular GauXC `DIRECT_VALENCE` and native
`PAW_ONE_CENTER` remain distinct pseudopotential density representations; agreement between periodic
and non-periodic atom-composite calculations does not imply equality with the direct AO-valence
result. Mixed all-electron and pseudopotential GAPW kinds use the same input syntax.
`ATOM_COMPOSITE` constructs every target atom block, adds hard-minus-soft primitive fields only for
the kinds that require them, and applies the matching per-kind adjoints. The `COMMON_GRID`
diagnostic does not provide this mixed per-kind reconstruction and therefore remains unavailable for
mixed core representations. The finite all-electron one-center representation error can be converged
independently through `DFT%QS%GAPW_1C_BASIS` and the radial and Lebedev kind grids. For example,
demanding molecular cross-checks can use `EXT_VERY_LARGE` together with 200 radial and 590 Lebedev
points. These settings are not imposed automatically because their cost is substantial and the
required quadrature depends on the element and target accuracy.

### Current Scope

The native-grid path provides energy, VXC, nuclear forces, and analytical stress for regular-grid
GPW with GTH/ECP pseudopotentials, all-electron GAPW, pseudopotential GAPW with either `GPW_TYPE` or
the PAW-like one-center correction, mixed all-electron/pseudopotential GAPW on `ATOM_COMPOSITE`, and
`METHOD GAPW_XC`. NLCC is supported for both the native regular-grid representation and
pseudopotential GAPW `PAW_ONE_CENTER`. Periodic `PAW_ONE_CENTER` uses the atom-centered composite
backend by default; its smooth lattice-image partitions, native-grid interpolation, periodic images,
and one-center fields are differentiated consistently for nuclear forces and strain.

For native-grid NLCC, CP2K adds the frozen-core density to each spin density in both real and
reciprocal space before constructing the Skala features. In the molecular atom-composite route the
same core field is evaluated analytically on the partitioned radial/Lebedev rows. The model is
evaluated once on the combined valence-plus-core primitive fields, retaining density/core and
gradient cross terms. **NLCC augments $\rho$ and $\nabla\rho$, while $\tau$ remains valence-only.**
This follows CP2K's meta-GGA-like NLCC convention, but it is not identical to an all-electron
frozen-core representation because no core kinetic-energy density is supplied. Consequently, the
effect of NLCC on agreement with an all-electron reference must be validated for the target
chemistry rather than assumed to be systematically beneficial.

K-point density matrices use CP2K's standard weights and symmetry reduction. The tested scope
includes inversion-only reduction, full K290 reduction, and SPGLIB reduction for GPW/GTH,
all-electron GAPW, and PAW-like GAPW with GTH/ECP pseudopotentials.

ROKS, ADMM, and non-k-point multiple-image calculations remain outside the current scope.

Because this is an experimental interface, validate energies, forces, and stresses for the chosen
model and system before using it for production calculations.

## Troubleshooting

- `CP2K_GAUXC_STATUS_STDERR=1` mirrors GauXC status messages to standard error. This can be useful
  when a launcher or CI system does not retain the CP2K output file after an external-library
  failure.
- TorchScript models require a LibTorch installation compatible with CP2K's BLAS, ScaLAPACK, and
  OpenMP runtimes. Pre-built LibTorch distributions can bundle oneMKL symbols whose grouped
  SGEMM/DGEMM interface is incompatible with the same-named OpenBLAS entry points. For LP64 OpenBLAS
  builds, CP2K expands these grouped operations through the standard CBLAS interface. Other mixed
  BLAS interfaces still require a consistently built numerical stack.
- Do not preload oneMKL into an OpenBLAS-linked CP2K as a workaround: interposed complex BLAS
  symbols can break the ScaLAPACK k-point path.
- `OUTPUT_PATH` writes GauXC molecule and basis-set diagnostics to an existing directory. It
  requires GauXC to have been built with HDF5 support.

## See Also

- [](../../technologies/libraries)
- [](gpw)
- [](gapw)

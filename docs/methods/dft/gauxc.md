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

Keywords from one section are not accepted by the other, apart from the shared `USE_GPU` and
`PSEUDOPOTENTIAL_GAPW_REPRESENTATION` selectors. In particular, all other native-grid controls
(`ATOM_PARTITION`, `LAYOUT`, the `GAPW_COMPOSITE_*`/`GAPW_ATOM_COMPOSITE_*` diagnostics,
`GAPW_DENSITY_PARTITION`, and the model precision/chunking controls) belong to `SKALA_NATIVE`, while
`GRID`, `PRUNING_SCHEME`, `RADIAL_QUADRATURE`, `LB_EXECUTION_SPACE`, `INT_EXECUTION_SPACE`,
`LWD_KERNEL`, and `SKALA_RUNTIME` belong to `GAUXC`. Both sections use the same `USE_GPU` keyword to
select GPU or host execution.

```{contents} Table of Contents
---
depth: 3
---
```

## Choosing between GAUXC and native SKALA

For **non-periodic (isolated) systems**, use `&GAUXC` with `MODEL SKALA` as the default SKALA path.
GauXC's molecular quadrature is the established implementation for isolated calculations and is
generally the more accurate and cheaper choice there; it avoids the native real-space-grid
interpolation, cutoff, and periodic-image machinery.

For **compact periodic systems**, use `&SKALA_NATIVE`. The `GAUXC` molecular path cannot represent
compact periodic quadrature and provides no periodic neighbour-cell AO blocks, k-points, or periodic
stress tensor; its `PERIODIC_REFERENCE` mode only enables isolated-cell reference calculations.

| Capability               | `GAUXC`                            | `SKALA_NATIVE`          |
| ------------------------ | ---------------------------------- | ----------------------- |
| Isolated systems         | recommended, established           | supported               |
| Compact periodic systems | no (isolated-cell reference only)  | selected GPW/GAPW cases |
| K-point density matrices | no                                 | supported               |
| Analytical stress tensor | no (use `STRESS_TENSOR NUMERICAL`) | supported               |
| NLCC pseudopotentials    | no                                 | supported               |

Both paths evaluate the same SKALA model but with different numerical representations. Accuracy and
cost should still be checked for the target system: converge `GRID`/`PRUNING_SCHEME` for `GAUXC`,
and `ATOM_PARTITION`/`LAYOUT` plus the CP2K grid cutoffs for `SKALA_NATIVE`.

## Standard input examples

Copy one of the following sections as a starting point. Both use the built-in Skala model selected
with `MODEL SKALA`; set `SKALA_MODEL` (host) and/or `SKALA_CUDA_MODEL` (GPU) as described under
[Models and environment variables](#models-and-environment-variables).

### Standard GauXC section

For an isolated system evaluated with GauXC's molecular quadrature:

```text
&XC
  &XC_FUNCTIONAL
    &GAUXC
      MODEL SKALA
      GRID SUPERFINE
      PRUNING_SCHEME UNPRUNED
      USE_GPU AUTO
    &END GAUXC
  &END XC_FUNCTIONAL
&END XC
```

- `MODEL SKALA` is the built-in Skala model; use `MODEL path/to/model.fun` for a custom model, or
  omit `MODEL` and set `FUNCTIONAL PBE` for a conventional GauXC functional.
- `GRID SUPERFINE` and `PRUNING_SCHEME UNPRUNED` are the recommended Skala settings; they are the
  Skala defaults but shown here explicitly, since coarse grids must be converged for production.
- `USE_GPU AUTO` uses the GPU when available; use `USE_GPU HOST` for CPU-only runs.
- The molecular path is intended for isolated cells; for a periodic input used as an isolated-cell
  reference, add `PERIODIC_REFERENCE T` (see
  [Periodic reference calculations](#periodic-reference-calculations)).
- Run GauXC with one MPI rank and one GPU; extra MPI ranks do not speed it up (see
  [Performance recommendations](#performance-recommendations)).

### Standard native SKALA section

For a GPW/GAPW calculation on CP2K's real-space grids:

```text
&XC
  &XC_FUNCTIONAL
    &SKALA_NATIVE
      MODEL SKALA
      USE_GPU HOST
      ATOM_PARTITION SMOOTH
      LAYOUT ATOM_COMPOSITE
      ATOM_CHUNKS T
    &END SKALA_NATIVE
  &END XC_FUNCTIONAL
&END XC
```

- `SKALA_NATIVE` must be the only XC functional.
- `MODEL SKALA` resolves `SKALA_MODEL` on the host path, or `SKALA_CUDA_MODEL` when GPU execution is
  selected; an explicit `.fun` path overrides both.
- `USE_GPU HOST` selects CPU execution, which is the recommended default for energy/force work (see
  [Performance recommendations](#performance-recommendations)).
- `ATOM_PARTITION SMOOTH` is required for forces and stress; `LAYOUT ATOM_COMPOSITE` is the default.
- For pseudopotential GAPW, add `PSEUDOPOTENTIAL_GAPW_REPRESENTATION PAW_ONE_CENTER` to reconstruct
  the one-center primitive fields before the model evaluation (otherwise `DIRECT_VALENCE` is used);
  see [GAPW density representations](#gapw-density-representations).
- `DIAGNOSTICS T` (optional) prints the electron count, spin moment, and summed feature weights for
  validation.

## Performance recommendations

Benchmarks of the periodic-water SKALA/GauXC inputs on an A40 node show a clear split between the
two paths:

- **GauXC**: run it with **one MPI rank and one GPU**, and use **OpenMP threads** (not additional
  MPI ranks) to occupy the remaining CPU cores. The molecular-quadrature path does not currently
  parallelize across MPI ranks; its runtime is dominated by the GauXC backend and is essentially
  independent of the rank count. Additional ranks do not reduce the wall time and only add
  communication and memory overhead, so keep one rank per GPU.
- **Native SKALA (`SKALA_NATIVE`)**: run it on the **CPU**. GPU acceleration is modest for energy
  and force evaluations on small and medium systems (close to the optimized CPU path), and when
  several MPI ranks share the GPUs the native path becomes slower than on the CPU. For large systems
  the GPU may nevertheless help and is worth benchmarking. Prefer more OpenMP threads over MPI
  ranks; 2 MPI ranks with 8 OpenMP threads per rank is a good default.
- Multi-rank GPU execution of the native response/Hessian is not reliable; such calculations should
  use few MPI ranks with many OpenMP threads, or stay on the CPU.

These are throughput guidelines, not correctness limits; validate the chosen setup for the target
system and model.

## Models and environment variables

A non-`NONE` `MODEL` selects a Skala model for either section. The model can be a `.fun` file or an
installed model name. Only the literal `MODEL SKALA` is resolved from
`SKALA_MODEL`/`SKALA_CUDA_MODEL`; an explicit `.fun` path or custom model name is used directly. Any
active `MODEL` is treated as a Skala/OneDFT model and uses the Skala runtime defaults
(`GRID`/`PRUNING_SCHEME`, `LWD_KERNEL`, `SKALA_RUNTIME`). In `GAUXC`, the underlying `FUNCTIONAL` is
optional for a model and defaults to `PBE`.

`MODEL` character values are limited to CP2K's input string length (80 characters). A longer model
path is rejected by the input parser; for such paths use `MODEL SKALA` with the `SKALA_MODEL` (host)
or `SKALA_CUDA_MODEL` (GPU) environment variables (resolved up to the path-length limit), or a short
relative path/symlink.

The native backend (which always runs a model) and the literal `MODEL SKALA` use `SKALA` as the
default `D3(BJ)` reference functional. A custom `.fun`/model name instead keeps its base
`FUNCTIONAL` as the D3 reference, because GauXC ships models such as `pbe.fun` that expect that
functional's damping; to use the official SKALA checkpoint by path, set `REFERENCE_FUNCTIONAL SKALA`
explicitly. Conventional GauXC (`MODEL NONE`, or `MODEL` equal to `FUNCTIONAL`) also uses that
`FUNCTIONAL` as the D3 reference, including its default `PBE`. For a custom GauXC model, set
`FUNCTIONAL` or `REFERENCE_FUNCTIONAL` explicitly when a dispersion reference is needed; the input
default does not identify a custom model. The native backend and `MODEL SKALA` emit the "no
dispersion correction is active" warning when no dispersion is set up; custom OneDFT models and
conventional GauXC do not. In all cases the dispersion correction must be requested explicitly via
`VDW_POTENTIAL`; it is never enabled automatically. SKALA is only defined for `D3(BJ)`: use
`PAIR_POTENTIAL/TYPE DFTD3(BJ)` with `PARAMETER_FILE_NAME dftd3.dat` (zero-damping `DFTD3` is not
supported and aborts).

The `.fun` format and available model checkpoints are defined by GauXC rather than CP2K; `.fun`
files use TorchScript serialization. The official Skala 1.1 Rev1 checkpoints can be downloaded
together with GauXC in the toolchain, or from Hugging Face with the `hf` command provided by the
`huggingface_hub` package:

```bash
hf download microsoft/skala-1.1 skala-1.1-rev1.fun --local-dir .
hf download microsoft/skala-1.1 skala-1.1-rev1-cuda.fun --local-dir .
```

Select a downloaded checkpoint explicitly with `MODEL ./skala-1.1-rev1.fun`, which overrides both
environment variables. Alternatively, keep `MODEL SKALA`: host execution then resolves the model
from `SKALA_MODEL`, and GPU execution from `SKALA_CUDA_MODEL`. The CUDA checkpoint is required for
GPU runs and CP2K does not fall back to `SKALA_MODEL` (the CPU checkpoint is not device-compatible).
For the model interface and available checkpoints, consult
[GauXC/Skala model documentation](https://microsoft.github.io/skala/gauxc/c-library.html#download-checkpoint-from-huggingface)
and obtain `.fun` files only from trusted sources.

`MODEL_FP64` (default `T`, `SKALA_NATIVE` only) promotes float32 numerical state and explicit
floating-point casts in the TorchScript model to double precision while retaining the trained
parameter values exactly. This improves SCF and geometry-derivative consistency for mixed-precision
exports, but fp64 arithmetic is much slower than fp32 on most GPUs. Set `MODEL_FP64 F` to retain the
export's native precision when validating the corresponding accuracy/performance trade-off.

## GPU and execution spaces

`USE_GPU` selects GPU or host execution for both sections:

- `AUTO` (default) uses the GPU when CP2K and the selected backend are built with CUDA support, and
  aborts if the build selects the GPU but no usable device is found.
- `HOST` forces host-only execution.
- `GPU` requires a usable GPU and aborts if none is found.

For `GAUXC`, `LB_EXECUTION_SPACE` and `INT_EXECUTION_SPACE` select where GauXC performs the load
balancing and quadrature integration. Unless set explicitly, both follow `USE_GPU` (`DEVICE` when
GPU execution is selected, otherwise `HOST`). A device runtime is created whenever **either** of
them is `DEVICE`; if no CUDA device or CUDA-enabled GauXC/LibTorch is available, a `DEVICE` request
aborts instead of silently falling back. `USE_GPU HOST` rejects an explicit `DEVICE` execution
space. CP2K prints the resolved spaces and runtime once, as in
`GAUXC| Execution spaces: LB ..., INT ..., runtime DEVICE|HOST`.

Some feature combinations are currently host-only in the GauXC device backend:
`MODEL_GRADIENT_RUNTIME SELF` analytical gradients, CDFT with multiple Skala runtimes, and
`PSEUDOPOTENTIAL_GAPW_REPRESENTATION PAW_ONE_CENTER_SPLIT`. Set `USE_GPU HOST` for these until the
device backend covers them.

GauXC device tuning keywords (see the input reference for defaults):

- `DEVICE_RUNTIME_FILL_FRACTION` (default `0.1`) preallocates this fraction of currently available
  GPU memory for the device runtime. Smaller values leave more memory for the Skala Torch model;
  larger values reduce allocator churn but may exhaust the device.
- `BATCH_SIZE` (default `512`) sets the quadrature points per integrator batch; larger batches
  reduce launch overhead but increase device memory use.
- `LWD_KERNEL` selects the local-work driver: `AUTO` resolves to `SCHEME1-CUTLASS` for `MODEL SKALA`
  with `INT_EXECUTION_SPACE DEVICE` when GauXC was built with CUTLASS, and otherwise defers to
  GauXC; `DEFAULT` always uses GauXC's default; `SCHEME1-CUTLASS` forces the CUTLASS grouped
  local-potential update.

For `SKALA_NATIVE`, the GPU is selected by CP2K's offload device policy, i.e. the same
rank-to-device mapping used by DBCSR, the grid library, and ELPA. Define `CUDA_VISIBLE_DEVICES` per
rank when a custom mapping is needed. There is no separate SKALA device keyword, so SKALA cannot
move other GPU components to a different device.

## GAUXC: molecular quadrature

GauXC is selected as the only XC functional in the
[XC_FUNCTIONAL](#CP2K_INPUT.FORCE_EVAL.DFT.XC.XC_FUNCTIONAL) section. The following fragment selects
a conventional functional:

```text
&XC
  &XC_FUNCTIONAL
    &GAUXC
      FUNCTIONAL PBE
    &END GAUXC
  &END XC_FUNCTIONAL
&END XC
```

A `MODEL` switches to a Skala model (the `FUNCTIONAL` below the model defaults to `PBE`):

```text
&XC
  &XC_FUNCTIONAL
    &GAUXC
      MODEL path/to/model.fun
    &END GAUXC
  &END XC_FUNCTIONAL
&END XC
```

The molecular-quadrature Skala path defaults to `GRID SUPERFINE` and `PRUNING_SCHEME UNPRUNED`
unless set explicitly. These settings are recommended for force checks; coarser grids are accuracy
settings and should be converged for the target calculation.

### Periodic reference calculations

Periodic inputs are not a compact periodic GauXC implementation. To use the molecular path in a
periodic input as an isolated-cell reference calculation, explicitly set `PERIODIC_REFERENCE T`:

```text
&GAUXC
  PERIODIC_REFERENCE T
&END GAUXC
```

This reference path is restricted to `PERIODIC XYZ`, Gamma-point calculations with one AO image, and
`METHOD GPW` with GTH pseudopotentials. It uses a molecular quadrature and must not be used to
validate compact periodic materials.

### Skala runtime and gradients

For MPI calculations, `SKALA_RUNTIME` controls the communicator used for Skala energy and potential
evaluation: `AUTO` (default) uses the force-evaluation communicator for closed-shell calculations
and a replicated rank-local runtime for open-shell calculations; `MPI` forces the force-evaluation
communicator; `SELF` forces the replicated rank-local runtime. The corresponding
`MODEL_GRADIENT_RUNTIME AUTO` uses distributed analytical gradients when energy/VXC uses MPI and the
GauXC OneDFT gradient fix from [PR #222](https://github.com/wavefunction91/GauXC/pull/222) is
verified at build time, and otherwise retains rank-local gradients. `SELF` explicitly keeps the
rank-local gradient route. `MPI` requires verified support and an MPI energy/VXC runtime; an
incompatible request is rejected, not silently downgraded.

The toolchain pins GauXC commit `2c236c4ac9133dc70a7d668af5750eb6017a2aa4` and exports
`GAUXC_HAS_ONEDFT_GRADIENT_FIX` in its CMake package; GauXC's package version alone does not
identify this fix. Unmarked external installations retain the legacy high-angular-momentum and MPI
safeguards, so analytical high-angular-momentum and distributed OneDFT gradients require a GauXC
package that advertises this capability.

### GAPW density representations

Conventional GauXC with `METHOD GAPW` requires all-electron potentials. Skala models additionally
support pseudopotential GAPW calculations, selected by `PSEUDOPOTENTIAL_GAPW_REPRESENTATION` (shared
with `SKALA_NATIVE`):

- `DIRECT_VALENCE` (default) evaluates the model on the direct valence density and is the GPW-like
  route for GTH/ECP kinds, irrespective of the kind's `GPW_TYPE`.
- `PAW_ONE_CENTER` reconstructs density, density gradient, and kinetic-energy density as smooth plus
  hard minus soft before Skala evaluation, retaining all 15 pairwise cross terms among the six
  smooth, hard, and soft spin-gradient components (14 beyond the smooth-density baseline) and the
  non-local couplings.
- `PAW_ONE_CENTER_SPLIT` keeps the legacy separately evaluated smooth plus hard-minus-soft energy as
  an explicit diagnostic. This expression is exact for semilocal GAPW XC but is not a mathematical
  identity for the non-local Skala model.
- `CP2K_DEFAULT` recovers the representation implied by the pre-existing `GPW_TYPE`, basis, and
  `FORCE_PAW` kind settings.

The selector applies only to pseudopotential GAPW kinds. All-electron `METHOD GAPW` retains its
all-electron AO density representation, and `METHOD GAPW_XC` selects CP2K's `rho_xc` density before
the corresponding one-center reconstruction. Mixed all-electron and pseudopotential systems need no
extra input: all-electron kinds contribute their one-center primitive fields, while each
pseudopotential kind follows the selected rule. In `GAUXC` the selector controls the molecular
one-center correction; in `SKALA_NATIVE` it controls the native GAPW primitive-field reconstruction
before the model is evaluated.

The one-center representation inherits the kind-dependent `RADIAL_GRID`, `LEBEDEV_GRID`, and
`HARD_EXP_RADIUS` controls, and established tighter settings should not be reduced for a Skala
calculation. `GAPW_ACCURATE_XCINT` keeps its normal role for classical GAPW XC, `CP2K_DEFAULT`, and
the split diagnostic; the combined `PAW_ONE_CENTER` term instead uses its common reconstructed
quadrature and is independent of the legacy accurate-XCINT weights and their derivatives. The
reconstructed expression conserves the electron number at the density-representation level, but its
finite radial/Lebedev integral retains the usual molecular-grid error. CP2K does not rescale the
density to force an exact numerical integral, since a density-dependent rescaling would modify the
functional and require additional VXC, force, and virial derivatives.

The `SKALA_NATIVE`-only `GAPW_DENSITY_PARTITION` and `ATOM_PARTITION` controls do not belong to
`GAUXC`; see [Atom and GAPW density partitions](#atom-and-gapw-density-partitions).

### Forces, stress and limitations

Molecular Skala forces are available for these GAPW and GAPW_XC cases. The direct GauXC route uses
analytical XC nuclear gradients, including g functions, when the OneDFT gradient fix is verified;
older GauXC installations retain the central finite-difference fallback for GAPW/GAPW_XC bases
beyond f shells. The separate conventional-functional high-l fallback is unchanged by the fix. The
`PAW_ONE_CENTER` representation propagates the Skala feature adjoint analytically through the CP2K
smooth-field interpolation, one-center reconstruction, atom partition, and NLCC center coordinates.
`FORCE_NUMERICAL_GRADIENT T` explicitly selects finite differences for diagnostics, including low-l
and GPW cases, with displacement `FORCE_NUMERICAL_GRADIENT_DX` (default `1.0E-4` bohr) at fixed AO
density; it costs six XC energy evaluations per atom and does not affect `SKALA_NATIVE` or the CP2K
one-center contribution. The selected molecular gradient method and runtime are printed when a
gradient cache is initialized.

`MOLECULAR_VIRIAL` is a finite-system diagnostic built from the nuclear gradients, not a periodic
stress tensor; `MOLECULAR_VIRIAL_DEBUG`/`MOLECULAR_VIRIAL_DEBUG_DX` add a finite-difference
cross-check. Analytical `STRESS_TENSOR` requests with GauXC abort because the molecular quadrature
is restricted to non-periodic/isolated systems; use `STRESS_TENSOR NUMERICAL` or `SKALA_NATIVE` for
analytical stress.

Direct molecular GauXC evaluation with NLCC pseudopotentials is not supported, because GauXC does
not receive the frozen-core density and its derivatives; this applies to conventional GauXC and
GauXC Skala models alike, and NLCC calculations must use `SKALA_NATIVE`. Non-local `VDW_POTENTIAL`
corrections, higher-XC-derivative response and kernel properties, and real-time propagation remain
unsupported through GauXC.

## CP2K-native SKALA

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

`MODEL` and its `SKALA_MODEL`/`SKALA_CUDA_MODEL` resolution are described under
[Models and environment variables](#models-and-environment-variables). `DIAGNOSTICS T` prints the
electron count, spin moment, and summed grid weights of the feature block supplied to Torch, which
is useful when validating a model or a periodic setup.

### CPU, CUDA and MPI

`SKALA_NATIVE` supports CPU and CUDA TorchScript evaluation, including k-point calculations. GPU
execution uses the shared `USE_GPU` keyword and CP2K's offload device policy described under
[GPU and execution spaces](#gpu-and-execution-spaces).

`ATOM_CHUNKS` (default `T`) distributes the model evaluation in atom blocks for MPI calculations and
can reduce peak CUDA memory. `ATOM_CHUNK_MAX_ROWS` (default `-1`, automatic padded-row cap) limits
the padded atom-grid rows per Torch call, accounting for the rectangular padding of unequal atomic
grid sizes; atomic blocks are never divided, so one block can exceed the limit. For `ATOM_COMPOSITE`
the split follows Skala's independent atom dimension and is therefore also used for analytical force
and stress evaluations, with the full input adjoints accumulated before CP2K applies the
interpolation, partition, and one-center derivatives.

For the molecular `PAW_ONE_CENTER` representation, each rank assembles only its owned atoms and the
radial hard/soft fields are replicated once per kind for cross-atom overlap. Every active rank
evaluates its complete local atom blocks and the rank-local Skala energies are summed; feature
adjoints stay on the owning rank, while the smooth plane-wave interpolation adjoint is summed
globally. Skala 1.1 retains an independent atom dimension through its non-local layers, so this
decomposition is exact. With CUDA and automatic device selection, MPI-local ranks execute their atom
blocks on distinct visible GPUs.

### Atom and GAPW density partitions

`ATOM_PARTITION` assigns native-grid rows to atomic feature blocks. `SMOOTH` (default) uses a
differentiable Becke-like partition. `HARD` assigns each point to its nearest periodic atom and is
intended for legacy energy/VXC checks: CP2K aborts if forces or the virial are requested with
`HARD`. Force and stress calculations therefore require `ATOM_PARTITION SMOOTH`, because derivatives
of the partition weights contribute to the Skala response.

`GAPW_DENSITY_PARTITION` is independent of the spatial atom partition and selects the one-center
primitive-field term for PAW-like `METHOD GAPW` and `METHOD GAPW_XC` calculations. `HARD_MINUS_SOFT`
(default) adds the hard-minus-soft density, density gradient, and kinetic-energy density to the
smooth fields before the single nonlinear Skala evaluation; `HARD_ONLY`, `SOFT_ONLY`, and `NONE` are
diagnostic variants.

The `GAPW_COMPOSITE_REFERENCE`, `GAPW_COMPOSITE_DIRECT_AO`, `GAPW_ATOM_COMPOSITE_REFERENCE`,
`GAPW_ATOM_COMPOSITE_DIAGNOSTIC`, `GAPW_ATOM_COMPOSITE_COMPONENTS`, and
`GAPW_ATOM_COMPOSITE_FD_STEP` keywords are diagnostics for validating the atom-composite
reconstruction (reference/composition toggles and the finite-difference step); they do not change
the default production path.

`LAYOUT` selects the grid on which the combined primitive fields are formed. `ATOM_COMPOSITE`
(default) interpolates the smooth field to GAPW radial/Lebedev grids and adds the hard-minus-soft
fields there before constructing the nonlinear Skala features. In periodic cells, compact Becke
seeds with equivalent translated neighbor environments assign the outer energy quadrature; their
normalization includes all images with nonzero compact support, so the atom-image weights sum to
one. For a fully periodic cell the compact window uses an inner plateau `inner = outer/2` where
`outer` is chosen from the equal-volume Wigner-Seitz radius `R_WS` of the periodic subspace:
`outer = k*R_WS` with `k` selected from the number of atoms per cell: `4*R_WS` for 1-3 atoms,
`3*R_WS` for 4-12 atoms, and `2*R_WS` for more than 12 atoms (3D). The same tiers are selected in
lower dimensions via the equivalent Wigner-Seitz-to-mean-spacing ratio `R_WS/spacing` with thresholds
0.94 and 1.44 (giving 1-2, 3-6, and >=7 atoms per cell in 2D, and 1, 2, and >=3 atoms in 1D). All
branches scale with the periodic-subspace measure (volume, in-plane area, or wire length). The
model's Gaussian descriptor convolutions
instead use the unpartitioned radial/Lebedev weights and the periodic fields on the complete
target-atom grid, since a self-image window would truncate those convolutions at a cell-dependent
distance. Radial/angular quadrature and the periodic energy partition still require convergence.
`COMMON_GRID` reconstructs the same fields on the regular grid and is retained as a cutoff-sensitive
diagnostic reference; it does not provide the mixed per-kind reconstruction and remains unavailable
for mixed core representations. This selector does not change the physical density representation
(all-electron GAPW, pseudopotential `DIRECT_VALENCE`, and pseudopotential `PAW_ONE_CENTER` keep
their semantics) and does not affect molecular GauXC quadrature. Molecular GauXC `DIRECT_VALENCE`
and native `PAW_ONE_CENTER` remain distinct pseudopotential density representations; agreement
between periodic and non-periodic atom-composite calculations does not imply equality with the
direct AO-valence result.

The finite all-electron one-center representation error can be converged independently through
`DFT%QS%GAPW_1C_BASIS` and the radial and Lebedev kind grids. For example, demanding molecular
cross-checks can use `EXT_VERY_LARGE` with 200 radial and 590 Lebedev points; these settings are not
imposed automatically because their cost is substantial and depends on the element and target
accuracy.

### Current scope

The native-grid path provides energy, VXC, nuclear forces, and analytical stress for regular-grid
GPW with GTH/ECP pseudopotentials, all-electron GAPW, pseudopotential GAPW with either `GPW_TYPE` or
the PAW-like one-center correction, mixed all-electron/pseudopotential GAPW on `ATOM_COMPOSITE`, and
`METHOD GAPW_XC`. NLCC is supported for the native regular-grid representation and pseudopotential
GAPW `PAW_ONE_CENTER`. Periodic `PAW_ONE_CENTER` uses the atom-centered composite backend by
default; its smooth lattice-image partitions, native-grid interpolation, periodic images, and
one-center fields are differentiated consistently for nuclear forces and strain.

For native-grid NLCC, CP2K adds the frozen-core density to each spin density in both real and
reciprocal space before constructing the Skala features; in the molecular atom-composite route the
same core field is evaluated analytically on the partitioned radial/Lebedev rows. The model is
evaluated once on the combined valence-plus-core primitive fields, retaining density/core and
gradient cross terms. **NLCC augments $\rho$ and $\nabla\rho$, while $\tau$ remains valence-only.**
This follows CP2K's meta-GGA-like NLCC convention but is not identical to an all-electron
frozen-core representation, because no core kinetic-energy density is supplied; validate the effect
against an all-electron reference for the target chemistry rather than assuming a systematic
benefit.

K-point density matrices use CP2K's standard weights and symmetry reduction; the tested scope
includes inversion-only, full K290, and SPGLIB reduction for GPW/GTH, all-electron GAPW, and
PAW-like GAPW with GTH/ECP pseudopotentials. ROKS, ADMM, and non-k-point multiple-image calculations
remain outside the current scope. Because this is an experimental interface, validate energies,
forces, and stresses for the chosen model and system before production use.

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

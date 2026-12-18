# Unit tests

This directory collects Fortran codes for standalone unit test binaries across modules.

## Unit tests from modules

Prior to moving the unit tests to this directory, many of them were directly under `src` except the
following ones:

- `src/aobasis/orbital_transformation_matrices_unittest.F`
- `src/common/gemm_square_unittest.F`
- `src/common/memory_utilities_unittest.F`
- `src/common/parallel_rng_types_unittest.F`
- `src/fm/cp_cfm_diag_unittest.F`
- `src/motion/cell_opt_utils_unittest.F`
- `src/mpiwrap/message_passing_thread_unittest.F`
- `src/pseudopotentials/atom_upf_unittest.F`
- `src/pseudopotentials/upf_inverse_unittest.F`
- `src/pseudopotentials/upf_local_integrals_unittest.F`
- `src/pseudopotentials/upf_projector_integrals_unittest.F`
- `src/pseudopotentials/semilocal_ecp_unittest.F`
- `src/pw/pw_unittest.F`
- `src/subsys/cell_types_unittest.F`
- `src/xc/skala_periodic_partition_unittest.F`
- `src/xc/xc_semilocal_unittest.F`

## Unit tests with command line argument

The following unit tests use `CALL get_command_argument` to receive command line argument:

- `parallel_rng_types_unittest.F` takes one optional integer as number of samples;
- `spectral_localizer_unittest.F` takes one optional flag `--column-grid` for grid transpose;
- `atom_upf_unittest.F`, `upf_local_integrals_unittest.F` and `upf_projector_integrals_unittest.F`
  takes one or more strings as the optional UPF audit files.

## Unit tests that use base_uses.f90

The file `src/base/base_uses.f90` provides some macros for handling warnings and errors with printed
messages, and is commonly used in source codes with `#include "base/base_uses.f90"` (note that it is
dependent on the relative path). The following unit tests use said file:

- `gx_ac_unittest.F`
- `spectral_localizer_unittest.F`
- `nequip_unittest.F`
- `message_passing_thread_unittest.F`
- `gemm_square_unittest.F`
- `wannier90_projections_unittest.F`

## Unit tests with dependency

The following unit tests are linked with some necessary external library, the lack of which blocks
installation of the corresponding binary:

- `gx_ac_unittest.F` is dependent on `GREENX` (`-DCP2K_USE_GREENX=ON`);
- `nequip_unittest.F` is dependent on `LIBTORCH` (`-DCP2K_USE_LIBTORCH=ON`);
- `message_passing_thread_unittest.F` is dependent on parallel environment (`-DCP2K_USE_MPI=ON`).

In addition, the following unit tests can be linked with some optional external library:

- `xc_semilocal_unittest.F` with `LIBXC`;
- `qs_charge_mixing_unittest.F` with `TBLITE`;
- `cp_cfm_diag_unittest.F` with `CUSOLVER` or `CUSOLVERMP`.

## Unit tests not included here

Some unit tests distributed in other packages or written in C are not collected here:

- `src/start/libcp2k_unittest.c`
- `src/grid/grid_unittest.c`
- `src/dbt/dbt_unittests.F`
- `src/dbt/tas/dbt_tas_unittest.F`
- `src/fft/fft_unittest.c`
- `src/fft/fft_api_unittest.F`
- `src/fm/cp_fm_diag_utils_unittest.F`

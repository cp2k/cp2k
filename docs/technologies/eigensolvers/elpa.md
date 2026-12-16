# ELPA

The [ELPA] library provides highly efficient and highly scalable direct eigensolvers for symmetric
(hermitian) matrices.

## CMake

[ELPA] is enabled with the following CMake option:

```bash
-DCP2K_USE_ELPA=ON
```

Pass `-DCP2K_ENABLE_ELPA_OPENMP_SUPPORT=ON` to CMake if ELPA was built with OpenMP support. Pass
`-DCP2K_ENABLE_ELPA_GPU=OFF` to CMake if ELPA was not built with GPU support.

## Cholesky decomposition

ELPA can also be selected for Cholesky decompositions of distributed dense matrices via the
[PREFERRED_CHOLESKY_LIBRARY](#CP2K_INPUT.GLOBAL.PREFERRED_CHOLESKY_LIBRARY) keyword:

```
&GLOBAL
  PREFERRED_CHOLESKY_LIBRARY ELPA
  ELPA_CHOLESKY_N_MIN 64
  [...]
&END GLOBAL
```

The [ELPA_CHOLESKY_N_MIN](#CP2K_INPUT.GLOBAL.ELPA_CHOLESKY_N_MIN) keyword sets the minimum matrix
size for which ELPA is used instead of ScaLAPACK.

Notes:

- ELPA is used on the CPU by default; if an ELPA GPU kernel is active (`ELPA_KERNEL` /
  `ELPA_COMPLEX_KERNEL` resolved to a GPU kernel and all ranks have a device), ELPA's GPU path is
  used instead.
- ELPA reports a non-positive-definite matrix locally on the rank owning the failing diagonal block
  and does not inform the other ranks, which then deadlock in MPI broadcasts. This affects ELPA's
  CPU implementation and GPU builds without cuSOLVER/rocSOLVER when more than one MPI rank is used.
  CP2K therefore keeps callers that can recover from a failed decomposition (the optional `info_out`
  argument, e.g. preconditioner fallbacks) on ScaLAPACK when no GPU kernel is active. Other
  non-positive-definite input on the CPU path will hang in ELPA rather than abort cleanly; use a
  patched ELPA or run with a single MPI rank if this can occur.
- Leading principal submatrices (decompositions of size `n` smaller than the matrix order) always
  use ScaLAPACK. The DBCSR Cholesky wrapper (`cp_dbcsr_cholesky`) goes through
  `cp_fm_cholesky_decompose`/`cp_fm_cholesky_invert` and therefore also honours this setting.
- `ELPA_CHOLESKY_N_MIN` defaults to 64.

[elpa]: https://elpa.mpcdf.mpg.de/

# cuSOLVER and cuSOLVERMp

For matrices local to one rank, CP2K can use the dense interface (cuSOLVERDn) of the CUDA Toolkit's
cuSOLVER library:

```bash
-DCP2K_USE_CUSOLVER=ON
```

Select `PREFERRED_DIAG_LIBRARY CUSOLVER` in `&GLOBAL`. The local solver requires neither cuSOLVERMp
nor its communication libraries. The minimum matrix order defaults to 512 and can be changed with
`CUSOLVER_N_MIN`. Without cuSOLVERMp, distributed matrices and orders above 16384 use the CPU
fallback. The upper limit reflects the 32-bit workspace sizes in the dense interface.

Enabling only cuSOLVERDn leaves the default diagonalization library unchanged. Enabling cuSOLVERMp
already includes the local solver and makes cuSOLVER the default.

NVIDIA [cuSOLVERMp] is a high-performance, distributed-memory, GPU-accelerated library that provides
tools for the solution of dense linear systems and eigenvalue problems.

## Dependencies

[cuSOLVERmp] < 0.7

- [CAL]: requires `libcal.\*` in the `$PATH`
- [UCC]: requires `libucc.\*` and `libucs.\*` in the `$PATH`

[cuSOLVERmp] >= 0.7

- [NCCL]: requires `libnccl.\*` in the `$PATH`

## CMake

[cuSOLVERMp] is enabled with the following CMake option:

```bash
-DCP2K_USE_CUSOLVER_MP=ON
```

The `FindCuSolverMP.cmake` module tries to automatically deduce the [cuSOLVERmp] version from the
`cusolvermp.h` header file, and enables the `CP2K_CUSOLVERMP_USE_NCCL` CMake option in case it finds
cuSOLVERmp >= 0.7.

## Generalized diagonalization

The `DIRECT_GENERALIZED_DIAGONALIZATION` global input keyword enables direct generalized
diagonalization paths that avoid a CP2K-side Cholesky reduction where the selected eigensolver
supports them. Both cuSOLVERDn and [cuSOLVERMp] support real symmetric and complex Hermitian
generalized eigenproblems. cuSOLVERDn can also compute just the lowest requested eigenpairs.

When [cuSOLVERMp] uses the NCCL backend, CP2K relies on the launcher or scheduler to bind MPI ranks
to GPUs. For example, assigning one GPU per rank with `CUDA_VISIBLE_DEVICES` is supported. CP2K only
checks that the CUDA device selected for each MPI rank is visible to that rank.

[cal]: https://developer.download.nvidia.com/compute/cublasmp/redist/libcal/
[cusolvermp]: https://docs.nvidia.com/cuda/cusolvermp/
[nccl]: https://developer.nvidia.com/nccl
[ucc]: https://github.com/openucx/ucc

# Parallel Runs and CPU Affinity

`cp2k.psmp` combines MPI processes (ranks) and OpenMP threads. CPU affinity determines which CPUs
each rank and thread may use; a suitable binding can improve parallel performance. For a complete
input example, see [Run a First Calculation](first-calculation.md).

For `cp2k.psmp` and `cp2k.ssmp`, an unset `OMP_NUM_THREADS` leaves the thread count to the OpenMP
runtime. Its default is implementation dependent and may depend on the CPUs available to the
process; it is not necessarily one or the number of cores allocated to each MPI rank. Set it
explicitly to match the intended resources per rank, together with the appropriate MPI or
scheduler binding options.

## CPU Binding

Open MPI applies process binding by default. This can affect hybrid MPI+OpenMP runs because the
launcher does not infer the number of OpenMP threads required by each MPI rank. A binding that is
appropriate for an MPI-only calculation can therefore leave each rank with too few CPUs for its
OpenMP threads.

For hybrid runs, inspect the resulting mapping and binding, for example with
`mpirun --display map,bind ...`. Depending on the scheduler allocation and node topology, either
disable binding with `--bind-to none` or explicitly allocate the required number of cores per rank,
for example with `--map-by slot:PE=<OMP_NUM_THREADS> --bind-to core`.

For example, with Open MPI 5 on one node and four allocated physical cores, run two ranks with two
threads each:

```shell
OMP_NUM_THREADS=2 OMP_PLACES=cores OMP_PROC_BIND=close \
  mpirun -np 2 --map-by slot:PE=2 --bind-to core cp2k.psmp -i input.inp
```

Here `PE=2` gives each rank two cores. Add `--display map,bind` to `mpirun` to inspect rank
placement, and set `OMP_DISPLAY_AFFINITY=TRUE` when checking thread placement. On SMT systems, an
OpenMP `core` place can include multiple hardware threads of the same physical core.

## Concurrent Calculations

For two such calculations on the same node, give each a disjoint set of four physical cores through
separate scheduler allocations or explicit core mappings, and use separate working directories.
Independent `mpirun` launches do not coordinate their binding: repeating the example can select the
same cores. On a cluster, follow the site's launch instructions and stay within the allocated CPUs;
`--bind-to none` does not reserve or separate cores for independent jobs.

See the
[Open MPI mapping and binding guide](https://docs.open-mpi.org/en/v5.0.11/man-openmpi/man1/mpirun.1.html#mapping-ranking-and-binding-options)
and [Slurm CPU binding guide](https://slurm.schedmd.com/resource_binding.html#srun) for placement
options and scheduler integration.

## Startup Warnings

On Linux, CP2K checks the actual OpenMP team at startup and warns once when:

- Multiple threads in a rank are all confined to one physical core, including its SMT siblings.
- All ranks use one thread and every rank on a node (at least two) shares the same effective CPU
  mask spanning multiple physical cores.

These checks do not change binding and skip unavailable affinity or topology information. They only
compare ranks within the current CP2K run, so they cannot detect overlapping allocations between
independent jobs or later changes in affinity.

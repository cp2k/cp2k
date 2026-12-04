# Troubleshooting

True to any advanced computational task, encounters to warnings and errors can be frequent and
inevitable when working with CP2K due to various reasons. Don't panic: this page analyzes a selected
catalog of possible issues and provides hints on how to address them.

This is a dynamic list attempting to cover more topics of interest; feel free to open requests for
expansion, but please read first and bear in mind the recommendations about asking questions on the
`SUPPORT.md` document. Moreover, here is a gentle reminder that the normal termination of a
computational task does not inherently guarantee scientifically meaningful, accurate, rigorous and
publishable results.

## The Whereabouts of Input & Output

Before diving into the CP2K problems and solutions, here is a quick recap of basics about
input/output of computer programming in general and of CP2K in particular. Well-versed or impatient
readers can skip to [](#problems-and-solutions) below.

The [standard streams](https://en.wikipedia.org/wiki/Standard_streams) of input/output connections
include **standard input** (`stdin`) for reading data, **standard output** (`stdout`) for writing
data and **standard error** (`stderr`) for writing error messages. In linux systems, they are
represented by [file descriptors](https://en.wikipedia.org/wiki/File_descriptor), standardized as
integer values 0 for `stdin`, 1 for `stdout` and 2 for `stderr`. During program execution, message
passing is controlled by [redirection](<https://en.wikipedia.org/wiki/Redirection_(computing)>) with
the `>` or `>>` syntax, and [pipeline](<https://en.wikipedia.org/wiki/Pipeline_(Unix)>) with the `|`
syntax.

A typical MPI-parallel CP2K run with the command below specifies the file `project.out` as `stdout`
to which a majority of log data is written, and the command-line interface (CLI) screen as `stderr`
to which error message is written if any.

```bash
mpirun -np 2 -x OMP_NUM_THREADS=1 cp2k.psmp -i project.inp -o project.out
```

With the following command, the file `project.out` is still `stdout` due to `1>` redirection, but at
the same time it is also `stderr` due to the subsequent `2>&1` redirection.

```bash
mpirun -np 2 -x OMP_NUM_THREADS=1 cp2k.psmp -i project.inp 1>project.out 2>&1
```

Replacing `-o project.out` with `| tee project.out` as follows, the `stdout` from CP2K will be piped
to the linux [`tee`](https://www.gnu.org/software/coreutils/manual/coreutils.html#tee-invocation)
utility, which prints log data to the CLI screen and the file `project.out` simultaneously. The
`stderr` is still the CLI screen as it is not redirected or piped.

```bash
mpirun -np 2 -x OMP_NUM_THREADS=1 cp2k.psmp -i project.inp | tee project.out
```

If CP2K is launched by job scheduling systems in a queue, the `stdout` and `stderr` may be set up
with its own configurations; for instance, the Slurm Workload Manager defines `--output=<filename>`
and `--error=<filename>` options for the [`srun` command](https://slurm.schedmd.com/srun.html).

A CP2K input file usually contains some sections named `PRINT` that dictates whether and where a
chunk of information will be printed. Take
[FORCE_EVAL/PRINT/FORCES](#CP2K_INPUT.FORCE_EVAL.PRINT.FORCES) as an example, which prints
`ATOMIC FORCES` if defined:

```text
&FORCE_EVAL
  &PRINT
    &FORCES ON
    &END FORCES
  &END PRINT
&END FORCE_EVAL
```

The `FILENAME` keyword inside the `&FORCES` section determines where the `ATOMIC FORCES` output
should go. As stated in the manual, the default value if not explicitly defined is a string written
as `__STD_OUT__` for "the screen or standard logger", which is synonymous with the `stdout`
described above. Setting `FILENAME` in other ways will create a separate file to write the output.

Note that certain types of tasks like vibrational analysis, nudged elastic band, swarm, farming,
..., have ***multiple*** output logs depending on the replica and parallelization in use; sometimes
the single primary log (specified by `-o` option above) may not be as informative or primitive as
the secondary logs (automatically generated per replica under the working directory) and it is
necessary to locate the exact issue(s) from the latter. This applies to warnings and errors too,
which in addition are typically issued on the first MPI rank of each replica.

In the rare cases of a lack of identifiable error messages, try rerunning the task with the
[GNU Debugger](https://sourceware.org/gdb/) to capture more information:

```shell
gdb --args cp2k.psmp -i project.inp
```

## Problems and Solutions

Faulty libraries are unfortunately very common that problems may be localized to a machine X or with
a dependency Y, or even in a period of time Z with certain external concurrent processes or other
users intervening; try ruling out these factors first with a separate installation, environment or
even other machines.

### Program is stuck or killed for unknown reason

When the program appears to freeze and stop updating any of the logs for outputs, check immediately
whether it is still running with `ps aux` or `top`/`htop` commands or with the job scheduler.

An out-of-memory (OOM) error can occur if the memory allocation for the program fails to meet the
actual requirement during execution. This may or may not have a clear-cut message due to uncertainty
in the timing, but may be confirmed in a re-run with the `free` or `ps aux` commands monitoring the
memory consumption. If allocating more memory is not viable, reducing the number of MPI parallel
processes or switching to MPI + OpenMP hybrid parallelism for the `psmp` build can reduce the total
memory consumption as a compromise.

If CP2K is built with [ELPA](../technologies/eigensolvers/elpa), it would be the default
diagonalization library. Setting [PREFERRED_DIAG_LIBRARY](#CP2K_INPUT.GLOBAL.PREFERRED_DIAG_LIBRARY)
to `SCALAPACK` can probably circumvent some bugs like in github issue
[#4484](https://github.com/cp2k/cp2k/issues/4484).

When running a hybrid DFT calculation, where it is well-known that the evaluation of {term}`ERI` for
[Hartree-Fock exchange](../methods/dft/hartree-fock/index) and the in-core storage tends to be very
memory-intensive, the upper bound of memory requirement depends on the number of MPI parallel
processes and the value of [MAX_MEMORY](#CP2K_INPUT.FORCE_EVAL.DFT.XC.HF.MEMORY.MAX_MEMORY) in MB.
The first SCF cycle is usually very time-consuming due to the necessary initial evaluation of ERI,
and so do not terminate the program too early as long as the memory is fine.

There are heavy tasks like optimization and nudged elastic band that have been reported to stuck for
indeterminate time, which have rarely been reproduced reliably. In case it happens, chances are that
adjusting the [OPTIMIZER](#CP2K_INPUT.MOTION.CELL_OPT.OPTIMIZER) or
[OPT_TYPE](#CP2K_INPUT.MOTION.BAND.OPTIMIZE_BAND.OPT_TYPE) can help, and utilizing the latest
restart file to re-run the job until convergence is recommended.

### Interleaved multiplicated output messages

A normal MPI parallel execution started as follows will be shown as 4 processes in `ps aux` or
`top`/`htop`, with the output log `project.out` reflecting the parallelization setup.

```bash
mpirun -np 4 -x OMP_NUM_THREADS=1 cp2k.psmp -i project.inp -o project.out
```

```text
 DBCSR| MPI: Number of processes                                               4
 DBCSR| OMP: Current number of threads                                         1
```

If instead 4 instances of the same message appear...

```text
 DBCSR| MPI: Number of processes                                               1
 DBCSR| OMP: Current number of threads                                         1
```

... along with many other interleaved and multiplicated lines like `PROGRAM STARTED AT {time}` and
`PROGRAM PROCESS ID {pid}`, then CP2K is not parallelized as intended, but run as several
independent processes that are all writing to a common output log in some indeterminate order. This
means that the environment is not configured properly and the active MPI library (as shown by
`which mpirun`) is not the one that CP2K has been linked to (as shown by `ldd cp2k.psmp`).

Check everything that determines the environment variables and paths, including but not limited to
`~/.bashrc` and `/etc/profile` files, modules, and conda envs. If the CP2K is built from source
[with toolchain](./build-from-source.md#toolchain-based-build), do not forget to source the
`cp2k_env` to load the dependencies as instructed.

### Asterisks, NaN or Inf in the output

This is a general fortran behavior about how a fixed-width field format handles a numeric value that
cannot be fitted in. For example, the edit descriptor `F12.6` specifies a real float-type field with
exactly 12 characters, including 6 for the fractional part and 1 for the decimal point (and 1 for
the minus sign if negative), thus leaving only 5 places for the integer part; if the value to be
printed is larger than 99999.999999 or smaller than -9999.999999, it would not fit in and a string
of asterisks `************` would be shown instead. Most of these field formats are designed with
output layout, value precision and possible range in mind, so the presence of a string of asterisks
in the place of numeric output should invoke some doubts on the reliability of very large or very
small numeric results, even if the calculation looks fine otherwise. Note that there are some format
specifications like the PDB file and the Gaussian cube file where the entries have some restricted
fixed-width field formats for writing or reading, while others like the XYZ file are more lenient.

Beyond that, abnormal values may be represented as `NaN` for "Not a Number" or `Inf` for Infinity,
padded with whitespaces to satisfy the width of the edit descriptor. Sometimes they may be caught
with an error message like `{something} is an abnormal value (NaN/Inf)` instead. These marks in the
output suggest that something numerically unstable has gone haywire and needs developer attention.

### A certain type object was expected, found something else

```text
A (integer|floating point|string) type object was expected, found (end of line|<something>),
File: <filename>, Line: <line>, Column: <col>
```

This kind of error arises from the parser of input files, and naturally is resolved by preparing or
editing the file in accordance with the manual. Say, a structure input requiring XYZ format should
not use CIF, and the XYZ file should have number of atoms on the first line, comments on the second
line and each of the rest of (number of atoms) lines in a format of
`element-symbol X-coordinate Y-coordinate Z-coordinate`.

### CPASSERT failed

`CPASSERT` is one of the [](../development/error-handling) mechanisms in CP2K intended for
conditions that should hold most of the time, like some basic sanity checks for correct data types,
matching matrix dimensions, or availability of essential elements for a certain routine. Therefore,
`CPASSERT failed` is a minimal blanket statement for these unlikely events, only indicating the code
location at the lower right corner of the message box.

When `CPASSERT failed` occur for a valid input file strictly following documentation, report to
developers and justify the situation where the condition fails. The message may be revised for a
clearer user-oriented phrasing upon reasonable request.

### Geometry check failed due to close atomic contacts

Formerly called `GEOMETRY wrong or EMAX_SPLINE too small`, the error can occur in different contexts
where closely contacting or outright overlapping atoms in the geometry are detected while building a
neighbor list. There should be a warning message right above to provide details. Two examples from
the latest version of CP2K are shown below, with excerpts for the preceding lines.

```text
 CELL_REF| Numerically orthorhombic:                                         YES
 CELL_REF| Periodicity                                                      NONE

 *** WARNING in fist_neighbor_lists.F:612 :: During subcell and neighbor ***
 *** list generation for topology_generate_util:topology_generate_bond,  ***
 *** the particles with index <3> and <2> are found at distance [au]     ***
 *** 0.00000000E+00 that is less than [au]  0.18897261E-01. Check the    ***
 *** geometry and force method, and if there is atomic motion, the step  ***
 *** size and velocity!                                                  ***
```

```text
 ---------------------------
 MD STEP:          164 / 200
 ---------------------------

 *** WARNING in fist_neighbor_lists.F:612 :: During subcell and neighbor ***
 *** list generation for fist_neighbor_list_control:list_control, the    ***
 *** particles with index <17> and <11> are found at distance [au]       ***
 *** 0.38268173E+01 that is less than [au]  0.41871511E+01. Check the    ***
 *** geometry and force method, and if there is atomic motion, the step  ***
 *** size and velocity!                                                  ***
```

The first example comes from the `topology_generate_util:topology_generate_bond` subroutine that is
invoked to process the chemical structure from input after parsing the cell definition. It is active
for every force method including Quickstep DFT; many quantum chemistry methods does not require
theoretically any definition of bonding or connectivity, but neighbor lists are still widely used in
implementation. The value 0.18897261E-01 a.u., or 0.01 angstrom, is the default value of the keyword
[BONDLENGTH_MIN](#CP2K_INPUT.FORCE_EVAL.SUBSYS.TOPOLOGY.GENERATE.BONDLENGTH_MIN) under the
`FORCE_EVAL/SUBSYS/TOPOLOGY/GENERATE` section; no atom pair should occur within a shorter distance,
regardless of whether a chemical bond in the intuitive sense is formed between them.

The error points to an oversight in the modelling workflow; following the relevant discussions in
[the FAQ](./foreword-and-faq.md#how-do-i-create-the-atomistic-model-for-cp2k-input) and the guide to
[starting structure](../methods/optimization/geometry_and_cell_opt.md#starting-structure-and-cell)
of an optimization task, inspecting the cell and coordinates in a visualization program and manually
fixing anomalies should help. Among the many possibilities of modelling errors and pitfalls, three
are frequently relevant:

- There are partial occupancies, alternate sites, or several overlapping models to represent the
  experimental observation of flexible conformations, substitutional defects, or fractional dopants;
- The definition of cell and periodicity gets lost during file conversion, say the `lattice=` record
  on the comment line of the extended XYZ is missed by other programs;
- The redefinition of cell vectors (most commonly by means of linear transformation) and the
  construction of surface slabs or supercells violate the original periodicity, or fail to
  deduplicate atoms sent to the same coordinate dictated by symmetry-equivalent positions.

The second example comes from the `fist_neighbor_list_control:list_control` subroutine that is used
on every step of a molecular dynamics (MD) simulation with Molecular Mechanics (MM) forcefields as
the force method. The `EMAX_SPLINE too small` as formerly phrased in the error message referred to
the [EMAX_SPLINE](#CP2K_INPUT.FORCE_EVAL.MM.FORCEFIELD.SPLINE.EMAX_SPLINE) keyword from the section
`FORCE_EVAL/MM/FORCEFIELD/SPLINE`, an important control for the splines in the evaluation of general
nonboned interactions such as non-excluded van der Waals interactions. A neighbor list is built up
for the spline algorithm and pairwise distances in the geometry are checked by default with keyword
[GEO_CHECK](#CP2K_INPUT.FORCE_EVAL.MM.NEIGHBOR_LISTS.GEO_CHECK) in the `MM/NEIGHBOR_LISTS` section.

There are several possible reasons why atoms start normally but become dangerously close in motion:

- The timestep or stepsize is too large, resulting in long-range displacement in one single step;
- The atomic velocities are too high due to initialization or temperature control;
- The high external pressure causes significant compression or distortion of the simulation cell;
- The light atoms, especially unconstrained hydrogens with strong electrostatic interactions or low
  torsion forces, get accelerated unphysically.

Again, visualizing the trajectory and locate the problematic atoms should help.

### Messages mentioning LSD

`LSD` is an alias for [UKS](#CP2K_INPUT.FORCE_EVAL.DFT.UKS) in some error messages such as
`Use the LSD option for an odd number of electrons` and `LSD: try to use a different multiplicity`.
[CHARGE](#CP2K_INPUT.FORCE_EVAL.DFT.CHARGE) and
[MULTIPLICITY](#CP2K_INPUT.FORCE_EVAL.DFT.MULTIPLICITY) options should be set correctly based on the
chemistry to be modelled. If the system is intended to be closed-shell, broken geometry like missing
or duplicated hydrogen atoms may give rise to the errors.

### SCF convergence trouble

`SCF run NOT converged` has a wide variety of causes and possible solutions, as discussed separately
on [](../methods/dft/convergence).

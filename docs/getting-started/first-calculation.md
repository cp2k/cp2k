# Run a First Calculation

This page walks through a small single-point energy calculation for a water molecule. It uses the
{term}`Quickstep` module for the density functional theory ({term}`DFT`), the Gaussian and plane
wave ({term}`GPW`) method, a molecular double-$\zeta$ basis set with Gaussian-type orbitals
({term}`GTO`), and Goedecker-Teter-Hutter ({term}`GTH`) pseudopotentials.

The example input demonstrates the syntax at near-minimum file length and still shows the typical
parts that matter for larger CP2K calculations. It is intentionally lightweight enough to run in a
few seconds, and can be submitted to a cloud server like the [CP2K Lab](https://lab.cp2k.com/) or a
precompiled binary in the release for the very first experience prior to a local [](installation) on
your machine.

```{contents} Table of Contents
---
local:
---
```

## Input File

The input file is available from [](h2o.inp) and is also included verbatim below for demonstration.

```{literalinclude} h2o.inp
```

## Running CP2K in the Command Line

The following assumes a successful installation of CP2K and a proper environment configuration. Run
the calculation with the installed CP2K binary as:

```shell
OMP_NUM_THREADS=1 cp2k.psmp -i h2o.inp -o h2o.out
```

For MPI-parallel runs, launch CP2K through the MPI launcher used on your system, for example:

```shell
mpirun -np 2 -x OMP_NUM_THREADS=1 cp2k.psmp -i h2o.inp -o h2o.out
```

The executable name depends on how CP2K was built, with the suffix one of the four possibilities of
`(p|s)(smp|dbg)` (`p` for parallel, `s` for serial, `smp` for symmetric multiprocessing and `dbg`
for debug):

| executable  |           meaning           |
| :---------: | :-------------------------: |
| `cp2k.psmp` | MPI + OpenMP parallel build |
| `cp2k.ssmp` |     serial/OpenMP build     |
| `cp2k.pdbg` |  MPI + OpenMP debug build   |
| `cp2k.sdbg` |  serial/OpenMP debug build  |

`cp2k.psmp` supports both MPI and OpenMP; in the `mpirun` command above, the `-np 2` argument starts
2 MPI processes and the `OMP_NUM_THREADS=1` declaration requests 1 OpenMP thread per process, thus
requiring a total of 2x1=2 logical cores. `OMP_NUM_THREADS=1` can be set either as an exported
environment variable, or (depending on the MPI library) as the `-x`/`-env` argument of `mpirun`.

Setting `OMP_NUM_THREADS=1` keeps this first example in a simple MPI-only layout. In practice, the
number of MPI processes and OpenMP threads may be adjusted based on the CPU and RAM allocated for a
CP2K task against its computational cost. Note that not all functionalities have been developed with
support or optimization for OpenMP parallelization yet; if sufficient memory is available, the more
preferable way is to run a task mostly or fully with MPI processes for parallelization.

`cp2k.ssmp` supports only OpenMP parallelization, with the total number of threads set by the same
`OMP_NUM_THREAD` environment variable. Conceptually `cp2k.psmp` with only 1 MPI process used behaves
like `cp2k.ssmp`. Each CP2K release provides a precompiled `cp2k-{version}-Linux-gnu-x86_64.ssmp`
binary with conservative compiler configurations.

```{tip}
In addition to the suffixes above, a symbolic link is also available for the first two in the form
of `cp2k.popt -> cp2k.psmp` or `cp2k.sopt -> cp2k.ssmp`. If CP2K is launched with `cp2k.popt` or
`cp2k.sopt`, the OpenMP parallel execution will use 1 thread per process, equivalent to having set
`OMP_NUM_THREADS=1` for `cp2k.psmp` or `cp2k.ssmp`.
```

The `-i` option of `cp2k.psmp` provides the input file name and `-o` provides the output file name.
To see the output printed to screen while also saving it into a file, replace the `-o h2o.out` part
with `| tee h2o.out` (i.e. piping the output to the linux `tee` command). A help message for the
available options can be printed with `cp2k.psmp -h`.

## Overview of Input Syntax

The input of CP2K is well-organized using a hierarchical structure. The basic elements of the syntax
are **SECTION** and **KEYWORD** in levels. Each **SECTION** opens with `&SECTION_NAME` and ends with
`&END SECTION_NAME`, both starting with a `&` character to distinguish with **KEYWORD**. Each of the
sections and keywords accept certain type and number of input values. Defining a section explicitly
enables the corresponding functionality; if keywords under an explicit section are not explicitly
given, they will implicitly use default values. Both the section names and the keyword names are
case insensitive.

Most keyword use the syntax `KEYWORD_NAME VALUE`, but there are two special cases:

- The `SECTION_PARAMETERS` of a section needs a value to be specified on the line that the section
  begins, that is, right after `&SECTION_NAME`.
- The `DEFAULT_KEYWORD` in a section needs the value(s) to be directly specified in the indicated
  format, that is, not preceded by any `KEYWORD_NAME`.

For a logical-type keyword:

- Any of `0`, `F`, `.F.`, `FALSE`, `.FALSE.`, `N`, `NO`, `OFF` will be parsed as false.
- Any of `1`, `T`, `.T.`, `TRUE`, `.TRUE.`, `Y`, `YES`, `ON` will be parsed as true.
- The absence of any of these values, that is when a logical keyword is written as an explicit "lone
  keyword", is by default to be parsed as true.

For a real-type keyword in need of a float-point numerical value:

- Both the usual notation of decimal expansion 0.001 and the scientific notation 1E-3 can be used.
- Values will be treated in double precision.
- Simple products and fractions combined with certain functions of a single number can be used like
  `2/3`, `0.3*COS(60)` or `-SQRT(3)/2`. The Fortran intrinsic math functions `COS`, `EXP`, `LOG`,
  `LOG10`, `SIN`, `SQRT`, and `TAN` are available in uppercase; the trigonometric functions `COS`,
  `SIN` and `TAN` interpret the argument as in degrees.
- Some keywords allow for a unit specification in a square bracket between the keyword name and the
  numerical value; internal unit conversion to *atomic units* happens right during parsing values
  before any subsequent calculation. Valid units are documented on the dedicated [](../units) page.

In an input file, inline or standalone comments can be marked with an initial `#` or `!` character,
which is useful for annotation purposes; a trailing `\` character at the end of a line marks line
continuation, useful for splitting a long list of values on multiple shorter lines for one keyword.

Indentation is not required, though a unit of two whitespaces for each level of section and the
keywords in a section is commonly used for clarity. There is also no strict requirement for their
ordering, but the convention for top-level sections is to put [GLOBAL](#CP2K_INPUT.GLOBAL) first,
[FORCE_EVAL](#CP2K_INPUT.FORCE_EVAL) last, and everything else in between.

## What the Input Does

The `h2o.inp` [input file](#input-file) starts with the [GLOBAL](#CP2K_INPUT.GLOBAL) section.

- [PROJECT](#CP2K_INPUT.GLOBAL.PROJECT_NAME) specifies the name of the project. The full name of
  this keyword is actually `PROJECT_NAME`, but `PROJECT` is accepted as an alias. It is independent
  of the name of the input file, but it determines the default prefix of output files.
- [RUN_TYPE](#CP2K_INPUT.GLOBAL.RUN_TYPE) is set to `ENERGY`, so CP2K evaluates just a single-point
  energy; force and stress will not be evaluated and atoms will not undergo any motion.
- [PRINT_LEVEL](#CP2K_INPUT.GLOBAL.PRINT_LEVEL) is not specified explicitly, so the default `MEDIUM`
  will be used to control the amount of output: information of `SILENT`, `LOW` and `MEDIUM` level
  will be printed whereas that of `HIGH` and `DEBUG` level will not. See [](#printing-information).

Subsequently, the [FORCE_EVAL](#CP2K_INPUT.FORCE_EVAL) section sets up the theoretical method and
system to evaluate the energy.

- The [METHOD](#CP2K_INPUT.FORCE_EVAL.METHOD) keyword selects `Quickstep`, the electronic-structure
  module of CP2K for density functional theory and related methods.
- The [DFT](#CP2K_INPUT.FORCE_EVAL.DFT) section contains specification for said method.
  - [BASIS_SET_FILE_NAME](#CP2K_INPUT.FORCE_EVAL.DFT.BASIS_SET_FILE_NAME) and
    [POTENTIAL_FILE_NAME](#CP2K_INPUT.FORCE_EVAL.DFT.POTENTIAL_FILE_NAME) tell CP2K where to find
    the basis-set and pseudopotential libraries; they are assumed to be in the directory that the
    CMake build option `CP2K_DATA_DIR` points to. `BASIS_SET_FILE_NAME` can be repeated for multiple
    basis set files; starting with release 2027.1 the `POTENTIAL_FILE_NAME` can also be repeated for
    more than one pseudopotential files.
  - As the water molecule has a spin multiplicity of 1 and no net charge in its closed-shell ground
    state, the [CHARGE](#CP2K_INPUT.FORCE_EVAL.DFT.CHARGE) uses the default of 0 implicitly,
    [MULTIPLICITY](#CP2K_INPUT.FORCE_EVAL.DFT.MULTIPLICITY) uses the default of 1 (for an even total
    number of electrons) implicitly, and there is no need to request for an unrestricted
    (spin-polarized) calculation with [UKS](#CP2K_INPUT.FORCE_EVAL.DFT.UKS).
  - The [QS](#CP2K_INPUT.FORCE_EVAL.DFT.QS) section is implicitly used; the Gaussian and plane wave
    method is set because the default of [METHOD](#CP2K_INPUT.FORCE_EVAL.DFT.QS.METHOD) is `GPW`.
  - The [MGRID](#CP2K_INPUT.FORCE_EVAL.DFT.MGRID) section controls the real-space integration grids
    used by the GPW method, where the [CUTOFF](#CP2K_INPUT.FORCE_EVAL.DFT.MGRID.CUTOFF) and
    [REL_CUTOFF](#CP2K_INPUT.FORCE_EVAL.DFT.MGRID.REL_CUTOFF) are explicitly given.
  - The [POISSON](#CP2K_INPUT.FORCE_EVAL.DFT.POISSON) section selects a Poisson solver for the
    electrostatic boundary condition; as an isolated water molecule is not periodic, the
    [PERIODIC](#CP2K_INPUT.FORCE_EVAL.DFT.POISSON.PERIODIC) is set as `NONE` and the
    [PSOLVER](#CP2K_INPUT.FORCE_EVAL.DFT.POISSON.POISSON_SOLVER) is set to `MT`.
  - The [SCF](#CP2K_INPUT.FORCE_EVAL.DFT.SCF) section controls the iterations of the self-consistent
    field ({term}`SCF`) method, with [EPS_SCF](#CP2K_INPUT.FORCE_EVAL.DFT.SCF.EPS_SCF) for accuracy
    and [MAX_SCF](#CP2K_INPUT.FORCE_EVAL.DFT.SCF.MAX_SCF) for maximum number of iterations.
  - The [XC](#CP2K_INPUT.FORCE_EVAL.DFT.XC) section selects the DFT exchange-correlation functional,
    in this case the GGA functional PBE with no Hartree-Fock exchange or dispersion correction.
- The [SUBSYS](#CP2K_INPUT.FORCE_EVAL.SUBSYS) section defines the system chemistry.
  - The [CELL](#CP2K_INPUT.FORCE_EVAL.SUBSYS.CELL) section sets up the cell vectors; although no
    periodic boundary condition ({term}`PBC`) is in use, a cell is necessary for the definition of
    integration grids and sufficient vacuum space needs to be included. Consistent with the Poisson
    solver above, the keyword [PERIODIC](#CP2K_INPUT.FORCE_EVAL.SUBSYS.CELL.PERIODIC) is set to
    `NONE`. The keyword [ABC](#CP2K_INPUT.FORCE_EVAL.SUBSYS.CELL.ABC) sets the lengths of three cell
    vectors `A`, `B`, `C` with default unit of angstrom; using the default values of three 90.0
    degrees in the omitted [ALPHA_BETA_GAMMA](#CP2K_INPUT.FORCE_EVAL.SUBSYS.CELL.ALPHA_BETA_GAMMA),
    they will be mutually orthogonal and aligned with the Cartesian axes. Alternatively, the cell
    vectors can be provided directly in three keywords [A](#CP2K_INPUT.FORCE_EVAL.SUBSYS.CELL.A),
    [B](#CP2K_INPUT.FORCE_EVAL.SUBSYS.CELL.B) and [C](#CP2K_INPUT.FORCE_EVAL.SUBSYS.CELL.C).
  - The [COORD](#CP2K_INPUT.FORCE_EVAL.SUBSYS.COORD) section gives the absolute Cartesian atomic
    coordinates with a default [UNIT](#CP2K_INPUT.FORCE_EVAL.SUBSYS.COORD.UNIT) of angstrom. Each
    line has the format of `KIND X Y Z`: a kind name followed by the three coordinate components. If
    the fractional coordinates with respect to the cell vectors are known instead, set keyword
    [SCALED](#CP2K_INPUT.FORCE_EVAL.SUBSYS.COORD.SCALED) to true.
  - The [KIND](#CP2K_INPUT.FORCE_EVAL.SUBSYS.KIND) sections choose one Gaussian basis set and one
    GTH pseudopotential for each kind of atom named in the `COORD` section above. The name of each
    kind of atom can simply use the corresponding element symbol from which the element is inferred.
    In case multiple kinds of atoms with the same element but different setups are needed, such as
    isotopes with distinct atomic mass ([MASS](#CP2K_INPUT.FORCE_EVAL.SUBSYS.KIND.MASS)), customize
    the name of each kind and set element at [ELEMENT](#CP2K_INPUT.FORCE_EVAL.SUBSYS.KIND.ELEMENT).

## Reading External Structure

Alternative to giving the cell vectors and atomic coordinates of a system in the input explicitly,
external files with certain supported formats can be provided for them.

- To read cell information, use [CELL_FILE_NAME](#CP2K_INPUT.FORCE_EVAL.SUBSYS.CELL.CELL_FILE_NAME)
  and [CELL_FILE_FORMAT](#CP2K_INPUT.FORCE_EVAL.SUBSYS.CELL.CELL_FILE_FORMAT) in the `CELL` section.
- To read atomic coordinates, instead of the [COORD](#CP2K_INPUT.FORCE_EVAL.SUBSYS.COORD) section as
  shown above, give the [TOPOLOGY](#CP2K_INPUT.FORCE_EVAL.SUBSYS.TOPOLOGY) section and use keywords
  [COORD_FILE_NAME](#CP2K_INPUT.FORCE_EVAL.SUBSYS.TOPOLOGY.COORD_FILE_NAME) and
  [COORD_FILE_FORMAT](#CP2K_INPUT.FORCE_EVAL.SUBSYS.TOPOLOGY.COORD_FILE_FORMAT).

Several file formats contain both the cell and coordinate data, such as `cif`, `pdb`, and `xyz` with
cell available as `lattice=...` on the comment line in the extended XYZ (EXTXYZ) specification. When
using any of them, specifying in the `TOPOLOGY` section once through the keywords `COORD_FILE_NAME`
and `COORD_FILE_FORMAT` is sufficient; the whole `CELL` section can be omitted but the cell is still
read. Compared with explicit input, there are caveats for external files given through `TOPOLOGY`:

- A file with multiple frames, records, or models of the cell and coordinate data is not supported;
- Atoms are all considered "complete", i.e. an atom occupies the site on its coordinate uniformly,
  and as warned in [a FAQ](./foreword-and-faq.md#how-do-i-create-the-atomistic-model-for-cp2k-input)
  there is no support for **fractional occupations**.

## Printing Information

In CP2K, the amount of output information is controlled by **printkeys**. A printkey is a special
type of input section with several predefined keywords. The `h2o.inp` example above does not use any
explicit printkeys for simplicity, so the printing behavior is controlled by default values and most
of the output information is expected in the `h2o.out`.

The [FORCE_EVAL/PRINT/PROGRAM_RUN_INFO](#CP2K_INPUT.FORCE_EVAL.PRINT.PROGRAM_RUN_INFO) section is an
example of a printkey. Two of the keywords are discussed here:

- The `SECTION_PARAMETERS` keyword, with the value written directly behind `&PROGRAM_RUN_INFO` on
  the same line, sets the presence or absence of the chunk of information in the output. `ON` always
  enables output whereas `OFF` always disables output. The other options ranging from `SILENT` to
  `DEBUG` is compared with [PRINT_LEVEL](#CP2K_INPUT.GLOBAL.PRINT_LEVEL) in the `GLOBAL` section.
- The `FILENAME` keyword determines where the output should go. As stated in the manual, the default
  value in this case if not explicitly defined is a string written as `__STD_OUT__` for the screen
  or standard logger. This is the standard output stream (`stdout`) in computer programming; see
  [another page](./troubleshooting.md#the-whereabouts-of-input-and-output) for the background.
  Setting `FILENAME` in other ways will create a separate file to write the output, as can be seen
  in other printkeys whose default value of `FILENAME` is not `__STD_OUT__`; most of the time it is
  automatically generated with the name prefixed by [PROJECT_NAME](#CP2K_INPUT.GLOBAL.PROJECT_NAME).

Note that extra information may need extra input sections/keywords and take extra time to obtain.
For instance, to request for a single-point force calculation in addition to the energy, two places
in `h2o.inp` needs to be modified: the [RUN_TYPE](#CP2K_INPUT.GLOBAL.RUN_TYPE) keyword should be set
to `ENERGY_FORCE`, and the [FORCE_EVAL/PRINT/FORCES](#CP2K_INPUT.FORCE_EVAL.PRINT.FORCES) section
should be added. As the default of `FILENAME` in `__STD_OUT__` in said `FORCES` section, the result
will be visible in `h2o.out`.

```text
  &PRINT
    &FORCES ON
    &END FORCES
  &END PRINT
```

The force on each atom is essentially the energy gradient with respect to its displacement; because
of the availability of analytical gradients for the PBE functional and the small size of the system,
the additional time cost is minuscule. This does not necessarily hold for larger systems.

It is worth mentioning that the `MEDIUM` level implicitly used in `h2o.inp` will also make the
[Mulliken](#CP2K_INPUT.FORCE_EVAL.DFT.PRINT.MULLIKEN) and
[Hirshfeld](#CP2K_INPUT.FORCE_EVAL.DFT.PRINT.HIRSHFELD) population analysis active, which can take
non-negligible additional time for a large system or a long simulation. Therefore, setting a `LOW`
or even `SILENT` level and selectively enabling individual printkeys would be a better practice.

For more details on printkeys, see [](../methods/restarting.md#printkey-and-iteration-levels).

## Checking the Result

At the end of `h2o.out`, CP2K prints the total energy in Hartree:

```text
ENERGY| Total FORCE_EVAL ( QS ) energy [hartree]
```

You should also see a line stating that the self-consistent field ({term}`SCF`) cycle converged. If
the SCF cycle does not converge, increase `MAX_SCF`, improve the initial guess, or use a more robust
SCF setup.

```{important}
Unless explicitly requested in input or labelled otherwise, quantities appearing in the output file
should be interpreted as in atomic units (`a.u.`). Atomic units are defined for physical quantities;
a list of unit conversion factors and relevant constants used in CP2K can be printed by setting the
[PHYSCON](#CP2K_INPUT.GLOBAL.PRINT.PHYSCON) under the `&GLOBAL/&PRINT` section to true.

In this example, the unit of energy printed on the `ENERGY| Total FORCE_EVAL ( QS ) energy` line is
controlled by the [ENERGY_UNIT](#CP2K_INPUT.FORCE_EVAL.PRINT.PROGRAM_RUN_INFO.ENERGY_UNIT) keyword
under the `&FORCE_EVAL/&PRINT/&PROGRAM_RUN_INFO` section, which defaults to `hartree`, the atomic
unit of energy. Other energy units like `eV` and `kcalmol` may be used instead. This particular
keyword is independent of the method used to evaluate energy, and the label `QS` may be adapted to
methods other than Quickstep DFT.
```

The timing table printed at the end of every CP2K run is useful for a first performance check. For
larger calculations, compare timings between MPI/OpenMP layouts and watch whether most of the time
is spent in grid operations, sparse matrix operations, diagonalization, or communication. For those
curious, see [explanation](../development/profiling.md#understanding-the-cp2k-timing-output).

A list of [REFERENCES](#CP2K_INPUT.GLOBAL.REFERENCES) will also be printed at the end for the large
number of relevant works of theoretical foundations and programming developments. Please acknowledge
them by giving descriptions and proper citations in publications.

## Another Example

The older page [How to Calculate Energy and Forces](https://www.cp2k.org/howto:static_calculation)
on `www.cp2k.org` talks about an energy and force calculation for a periodic crystalline solid (bulk
face-centered cubic Si) with additional settings.

## Next Steps

We recommend checking out the review paper *The CP2K Program Package Made Simple* [](#Iannuzzi2026)
with a [collection of examples](https://github.com/cp2k/cp2k-examples/tree/master/cp2k-made-simple).
The [`cp2k-examples`](https://github.com/cp2k/cp2k-examples) repository hosts a variety of showcases
for different CP2K features; the relevant directory will also be linked on other manual pages.

To use heavier tasks to benchmark performance, see `benchmarks` directory.

Other possible topics of interest are covered in more details elsewhere:

- Learn the idea behind GPW: [](../methods/dft/gpw)
- Learn about basis sets and pseudopotentials: [](../methods/dft/basis_sets),
  [](../methods/dft/pseudopotentials)
- Resolve or improve SCF convergence: [](../methods/dft/convergence)
- Test for convergence of [CUTOFF](#CP2K_INPUT.FORCE_EVAL.DFT.MGRID.CUTOFF) and
  [REL_CUTOFF](#CP2K_INPUT.FORCE_EVAL.DFT.MGRID.REL_CUTOFF): [](../methods/dft/cutoff)
- Learn about the periodicities and Poisson solvers: [](../methods/dft/electrostatics/index)
- Proceed to geometry optimization: [](../methods/optimization/geometry_and_cell_opt)
- Proceed to molecular dynamics simulation: [](../methods/sampling/molecular_dynamics)

## Video

```{youtube} qMR-NAaUheg
---
url_parameters: ?start=45
align: center
privacy_mode:
---
```

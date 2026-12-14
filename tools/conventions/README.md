# CP2K Coding Convention Check

This toolkit tests the custom CP2K coding conventions. It is part of the routine CP2K-CI checks
parallel to other [precommit](../precommit/README.md) checks, active for every pull request to the
repository and tracked [on dashboard](https://dashboard.cp2k.org/archive/conventions/index.html).

For Fortran codes, the python scripts `analyze_gfortran_ast.py` and `analyze_gfortran_warnings.py`
analyze the [abstract syntax tree](https://en.wikipedia.org/wiki/Abstract_syntax_tree) and the
compiler warnings respectively from a CP2K build. Meanwhile, C/C++ codes are analyzed with
[`clang-tidy`](https://clang.llvm.org/extra/clang-tidy/). They will report violations to the coding
conventions, which should ideally be fixed before merging; in the rare cases that violations are
justified or unavoidable, however, suppressions may be registered in `conventions.supp`. The number
of these suppressions is reported on dashboard regularly.

To perform this check, an MPI build of CP2K (`cp2k.psmp`) with type `RelWithDebInfo` or `Debug`,
preset `conventions` and option `-DCMAKE_Fortran_COMPILER_LAUNCHER=redirect_gfortran_output.py` is
required. This can be done locally with the Spack-based `make_cp2k.sh` script in the CP2K root
directory with the `--check_conventions`/`-cc` option.

## Messages

The list of messages from a convention check is migrated from `www.cp2k.org/conv` to this document.
Deprecated entries are preserved with a note.

### c001

⚠️ `Found ${statement} with unchecked STAT in "${proc}"`

✅ Please always check the content of the variable passed to `STAT=` in the very next statement.

### c002

> [!NOTE]
>
> This is deprecated in [#6508](https://github.com/cp2k/cp2k/pull/6508). The lack of `ONLY` in `USE`
> is now tested by fortitude rule [C121](https://fortitude.readthedocs.io/en/stable/rules/use-all/)
> in precommit. Beware that modules from an external library may also lack a `PRIVATE` statement; in
> this case, please report to upstream developers for fixing the visibility and releasing an update!

⚠️ `Module "${mod}" USEd without ONLY clause or not PRIVATE`

✅ Please start every Fortran module with `PRIVATE` to prevent accidental leakage of symbols.

This message can also appear when a module is used without an `ONLY` clause. However, in that case
the compiler warning `-Wuse-without-only` will also be triggered.

### c003

> [!NOTE]
>
> This is obsoleted in [#6531](https://github.com/cp2k/cp2k/pull/6531) by fortitude rules
> [C081](https://fortitude.readthedocs.io/en/stable/rules/initialisation-in-declaration/) and
> [C082](https://fortitude.readthedocs.io/en/stable/rules/pointer-initialisation-in-declaration/).

⚠️ `Symbol "${var}" in procedure "${proc}" is IMPLICIT-SAVE`

✅ Please either move the variable initialization to the routine body or add an explicit `SAVE`
attribute.

In Fortran, assigning a variable at declaration implicitly adds the
[`SAVE`](https://www.intel.com/content/www/us/en/docs/fortran-compiler/developer-guide-reference/2023-0/save.html)
attribute. As an
[unexpected consequence](https://www.fortran90.org/src/gotchas.html#variable-initialization-using-initialization-expression)
the variable gets persevered across subroutine invocations. In the C programming language these are
called static variables.

### c004

> [!NOTE]
>
> This is obsoleted in [#6531](https://github.com/cp2k/cp2k/pull/6531) by fortitude rule
> [C001](https://fortitude.readthedocs.io/en/stable/rules/implicit-typing/).

⚠️ `Symbol "${var}" in procedure "${proc}" is IMPLICIT-TYPE`

✅ Please start every Fortran module with `IMPLICIT NONE` to disable
[implicit typing](https://www.intel.com/content/www/us/en/docs/fortran-compiler/developer-guide-reference/2023-0/implicit.html).

### c005

⚠️ `Symbol "${var}" in procedure "${proc}" is THREADPRIVATE`

✅ Please don't use thread-private variables because they break easily.

The OpenMP standard guaranteed the persistence of thread-private variables only between consecutive
parallel regions and only under very specific conditions. Since any subroutine can open a parallel
regions (or might in the future) this construct is very brittle.

As a workaround simply allocate an array of size `omp_get_max_threads()`.

### c006

⚠️ `OMP PARALLEL without DEFAULT(NONE) found in "${proc}"`

✅ Please always include `DEFAULT(NONE)` when opening an OpenMP parallel region to avoid sharing a
variable accidentally.

### c007

⚠️ `Found CALL with NULL() as argument in procedure "${proc}"`

### c008

⚠️ `Found ASSOCIATE statement inside OMP PARALLEL region in procedure "${proc}"`

✅ Please don't use
[`ASSOCIATE`](https://www.intel.com/content/www/us/en/docs/fortran-compiler/developer-guide-reference/2023-0/associate.html)
inside an OpenMP parallel region because some compilers get it wrong.

See [#2668](https://github.com/cp2k/cp2k/issues/2668#issuecomment-1464056199) for details.

### c012

⚠️ `Found WRITE statement with hardcoded unit in "${proc}"`

✅ Please don't write to stdout directly (e.g. with `WRITE (*, *)` statement), but instead use a
[printkey](https://manual.cp2k.org/trunk/development/print-keys.html).

Printkeys allow the user to
[control](https://manual.cp2k.org/trunk/methods/restarting.html##printkey-and-iteration-levels) the
verbosity of the output.

### c013

⚠️ `Found DEALLOCATE with STAT argument in "${proc}"`

✅ Please don't pass `STAT=` to `DEALLOCATE` to ensure that the program stops after a failure.

A failed deallocation is always indicative of a bug (e.g. double free or segmentation fault) and the
program should not continue afterwards.

### c014

⚠️ `Found FLOAT in "${proc}"`

✅ Please use `REAL(KIND=)` with a kind defined in [`base/kinds.F`](../../src/base/kinds.F), such as
`dp` (for double precision) or `sp` (for single precision).

### c015

⚠️ `Found lossy conversion ${m.group(1)} without KIND argument in "${proc}"`

✅ Please clarify kinds explicitly (see for example [#6041](https://github.com/cp2k/cp2k/pull/6041))
for real values; most of the time the kind `dp` is used. The compiler warning `-Wconversion-extra`
is also triggered here.

### c016

⚠️ `Found type ${derived_type} without initializer`

✅ Please add
[default initialization](https://www.intel.com/content/www/us/en/docs/fortran-compiler/developer-guide-reference/2023-0/default-initialization.html)
to every derived type, for example like this:

```fortran
TYPE foo_type
   ! Primitive types.
   INTEGER                             :: my_int     = -1
   REAL(dp)                            :: my_real    = 0.0_dp
   LOGICAL                             :: my_logical = .FALSE.
   CHARACTER(LEN=42)                   :: my_string  = ""
   REAL(dp), DIMENSION(3)              :: my_array   = [1.0_dp, 2.0_dp, 3.0_dp]

   ! Arrays can also be initialized via broadcasting of a scalar.
   REAL(dp), DIMENSION(3)              :: my_array2   = 0.0_dp
     
   ! Pointers should be nullified.
   REAL(dp), DIMENSION(:), POINTER     :: my_pointer1 => NULL()
   TYPE(bar_type), POINTER             :: my_pointer2 => NULL()
  
   ! Derived types can be initialized through their constructor.
   TYPE(bar_type)                      :: my_derived  = bar_type()

   ! Allocatables get automatically nullified.
   REAL(dp), DIMENSION(:), ALLOCATABLE :: my_alloc
  
   ! Allocatables of derived types get auto initialized upon allocation.
   TYPE(bar_type), ALLOCATABLE         :: my_derived_alloc
END TYPE foo_type
```

### c101

⚠️ `Found CALL cp_fm_gemm in procedure "${proc}"`

✅ Please don't call `cp_fm_gemm` directly, but instead use `parallel_gemm` from
[`parallel_gemm_api.F`](../../src/parallel_gemm_api.F). It allows for
[switching](https://manual.cp2k.org/trunk/CP2K_INPUT/GLOBAL/FM.html#CP2K_INPUT.GLOBAL.FM.TYPE_OF_MATRIX_MULTIPLICATION)
between different implementation - in particular ScaLAPACK and COSMA.

### c102

⚠️ `Found CALL m_abort in procedure "${proc}"`

✅ Please don't call `m_abort` directly, but instead use the macro `CPABORT("message")` from
[`base/base_uses.f90`](../../src/base/base_uses.f90). See
[error handling](https://manual.cp2k.org/trunk/development/error-handling.html).

### c103

⚠️ `Found CALL mp_abort in procedure "${proc}"`

✅ Please don't call `mp_abort` directly, but instead use the macro `CPABORT("message")` from
[`base/base_uses.f90`](../../src/base/base_uses.f90). See
[error handling](https://manual.cp2k.org/trunk/development/error-handling.html).

### c104

⚠️ `Found CALL RANDOM_NUMBER in procedure "${proc}"`

✅ Please don't call `RANDOM_NUMBER`, but instead use
[`common/parallel_rng_types.F`](../../src/common/parallel_rng_types.F).

### c105

⚠️ `Found CALL RANDOM_SEED in procedure "${proc}"`

✅ Please don't call `RANDOM_SEED`, but instead use
[`common/parallel_rng_types.F`](../../src/common/parallel_rng_types.F).

### c106

⚠️ `Found CALL EXECUTE_COMMAND_LINE in procedure "${proc}"`

✅ Please don't call `EXECUTE_COMMAND_LINE`, but instead use a workflow engine like
[AiiDA](%5Bhttps://www.aiida.net). See [#6183](https://github.com/cp2k/cp2k/issues/6183).

### c107

⚠️ `Found CALL GET_ENVIRONMENT_VARIABLE in procedure "${proc}"`

✅ Please don't use environment variables to steer calculations, as this hurts reproducibility.
Instead, just add an input keyword.

### c201

⚠️ `Found GOTO statement in procedure "${proc}"`

✅ Please don't use the `GOTO` statement because it's
[harmful](https://doi.org/10.1145/362929.362947) and [dangerous](http://xkcd.com/292/).

### c202

> [!NOTE]
>
> This is obsoleted in [#6531](https://github.com/cp2k/cp2k/pull/6531) by fortitude rule
> [OB071](https://fortitude.readthedocs.io/en/stable/rules/forall-statement/). For migration to
> Fortran 2018 see also [#6481](https://github.com/cp2k/cp2k/issues/6481).

⚠️ `Found FORALL statement in procedure "${proc}"`

✅ Please don't use the `FORALL` statement because it's deprecated since Fortran 2018.

### c203

⚠️ `Found OPEN statement in procedure "${proc}"`

✅ Please don't call `OPEN` directly, but instead use the wrappers from
[`common/cp_files.F`](../../src/common/cp_files.F).

### c204

⚠️ `Found CLOSE statement in procedure "${proc}"`

✅ Please don't call `CLOSE` directly, but instead use the wrappers from
[`common/cp_files.F`](../../src/common/cp_files.F).

### c205

⚠️ `Found STOP statement in procedure "${proc}"`

✅ Please don't call `STOP` directly, but instead use the macro `CPABORT("message")` from
[`base/base_uses.f90`](../../src/base/base_uses.f90). See
[error handling](https://manual.cp2k.org/trunk/development/error-handling.html).

### bugprone-unsafe-functions

⚠️ `function '${foo}' is banned; it should not be used`

✅ In C code, [some functions](./clang-tidy.yaml) have been banned. Please don't use them.

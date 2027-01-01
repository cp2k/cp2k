# Build from Source

CP2K uses the [CMake](https://cmake.org) build system, which detects dependencies and controls the
compilation process. This page describes how to obtain a complete CP2K source tree, prepare the
dependencies and build and install CP2K.

```{note}
Historical releases from 2025 or prior used a custom system based on GNU Make and ARCH files, which
has been deprecated due to portability and maintenance difficulties. There is no longer interest in
providing tech support and documentation for it outside of legacy materials.

The 2026.1 release was the first to exclusively rely on the CMake build system, but the appropriate
[](./build-from-source.md#cmake-configuration-options) had to be assembled manually due to a lack
of automation. The inconvenience has been addressed since the subsequent 2026.2 release, which
introduced the scripts `build_cp2k.sh` (for a [](./build-from-source.md#toolchain-based-build)) and
`make_cp2k.sh` (for a [](./build-from-source.md#spack-based-build-via-make_cp2ksh)).

As such, the following documentation applies to the current CP2K master branch and release versions
`2026.2` and newer.
```

```{contents} Table of Contents
---
depth: 4
local:
---
```

## Obtaining source code

CP2K is available as a versioned release tarball or through the Git repository. The directory
produced by either method is the root of the CP2K source tree, referred to below as `CP2K_ROOT`.

### Release tarballs

For a stable released version, download the versioned `cp2k-{version}.tar.bz2` asset from the
[CP2K releases](https://github.com/cp2k/cp2k/releases) page and unpack it:

```shell
tar -xjf cp2k-{version}.tar.bz2
cd cp2k-{version}
```

```{tip}
It is strongly recommended to use the versioned release tarball rather than GitHub's automatically
generated `Source code` archive, especially for version \<=2025.2. The versioned tarball is the
release artifact and contains any source components bundled for that release.

A good practice for downloading anything from the Internet is to verify the file integrity with a
checksum. Use `sha256sum cp2k-{version}.tar.bz2` (or the equivalent on other Linux distro) to get
the SHA256 string of the downloaded file, and compare it with what is provided on the releases page
for the version tarball; only when they match should the file be trusted.
```

### Git checkout

A Git checkout is appropriate for development builds or when a particular branch is required:

```shell
git clone https://github.com/cp2k/cp2k.git cp2k
cd cp2k
```

To check out a supported release branch, replace the branch name as appropriate:

```shell
git clone --recursive -b support/v{version} https://github.com/cp2k/cp2k.git cp2k
cd cp2k
```

The `--recursive` is important for versions \<=2025.2, since it includes the DBCSR submodule. If the
repository was cloned without `--recursive`, initialize the required submodule before building:

```shell
git submodule update --init --recursive
```

```{warning}
When configuring CP2K with CMake after building the toolchain inside a CP2K Git checkout with tags,
DBCSR revision detection can use the enclosing CP2K repository and generate incorrect DBCSR version
metadata, causing CMake report an error regarding the DBCSR package discovery; see
[issue #5184](https://github.com/cp2k/cp2k/issues/5184). Therefore, use the versioned release
artifact rather than a Git tag for released CP2K versions.
```

## Setting up dependencies and building CP2K

At a minimum, CP2K requires a modern suite of Fortran and C compiler compliant with the F2008
(`-std=f2008`) and C2011 (`-std=c11`) standards respectively. For an up-to-date list of supported
compiler flavors, versions and known limitations, see the GitHub Wiki page on
[Compiler Support](https://github.com/cp2k/cp2k/wiki/Compiler-Support).

In addition, CP2K requires [DBCSR](https://github.com/cp2k/dbcsr/), BLAS, LAPACK, FFTW, and
[libwignernj](https://github.com/susilehtola/libwignernj) 0.8 or newer; on top of these, MPI builds
require MPI and ScaLAPACK.

Detailed descriptions of available dependencies can be found in the technologies section:

- **[](../technologies/eigensolvers/index)**
- **[](../technologies/accelerators/index)**
- **[](../technologies/libraries)**

Utilities available from package managers `apt-get`, `dnf` and the like, such as `python3`, `pip`,
`git`, `less`, `make`, `sed`, `tar`, `wget`, `zlib`, `unzip`, `bzip2`, and `xz` (this is not an
exhaustive list) are assumed to be readily available infrastructure.

The following two methods provide a CP2K-managed dependency stack. For a manually managed
environment, use the [CMake configuration](#cmake-configuration-options) described at the end.

### Toolchain-based build

The toolchain scripts under the `tools/toolchain` directory build a CP2K-compatible, self-contained
dependency stack and prepare the environment for a subsequent CP2K build. It is operated from the
`install_cp2k_toolchain.sh` script and accompanied by `build_cp2k.sh`. To enter the directory from
`CP2K_ROOT` and read help messages and the complete list of options, run:

```shell
cd ./tools/toolchain/
./install_cp2k_toolchain.sh --help
./build_cp2k.sh --help
```

To configure and install the dependencies requested by default options, run:

```shell
./install_cp2k_toolchain.sh
```

By default, the dependencies will be built under `tools/toolchain/build/` and installed under
`tools/toolchain/install/`. After completion, run the suggested command in the same working
directory to build and install a copy of CP2K that is linked against them:

```shell
./build_cp2k.sh -j {nprocs} --preset native-gnu-x86_64
```

The `-j {nprocs}` argument sets the number of parallel build jobs; it can be omitted for automatic
detection of all available CPUs on the current machine, or it can be specified to overwrite the
default value. The `--preset` argument specifies a CMake preset, which will be explained below at
[](#cmake-configuration-options); here, the `install_cp2k_toolchain.sh` option `--target-cpu=native`
(default if omitted) will suggest an appropriate preset based on the compiler and architecture, e.g.
`native-gnu-arm64` on a Mac with Apple Silicon.

`build_cp2k.sh` configures, builds, and installs CP2K with `tools/make_cp2k/build_cp2k.sh`, which
requires [Ninja](https://ninja-build.org). The toolchain installs Ninja by default; a Ninja of the
system can be used instead with the option `--with-ninja=system` of `install_cp2k_toolchain.sh`.

Everything is under the `CP2K_ROOT` directory mentioned above by default: the CP2K build tree in
`build/`, and the headers, modules, binary executables and a `cp2k_env` file in `install/`. Options
are also available to make installed dependencies and program outside of the source tree.

```shell
./install_cp2k_toolchain.sh --install-dir=/opt/cp2k/toolchain
./build_cp2k.sh --prefix /opt/cp2k -j {nprocs} --preset native-gnu-x86_64
```

Remember to always source the `cp2k_env` file before starting the program in the current shell and
session. (This is easy to miss on a HPC server where one submits jobs from a login node to another
computing node with job scripts!) For instance, if `CP2K_ROOT` is `/opt/cp2k`, the `--prefix` option
of `build_cp2k.sh` is the default (i.e. `install`), then a quick look at the version information
would use the commands below (as input to the command line prompt or as part of the job script).

```shell
source /opt/cp2k/install/cp2k_env
cp2k.psmp -v
```

The intended output is something like this, with the block of compiler options omitted for brevity.

```text
 CP2K version 2026.2
 Source code revision git:c92cc08
 cp2kflags: omp libint fftw3 libxc elpa parallel scalapack mpi_f08 cosma libxs spglib openblas libdftd4 s_dftd3 mctc-lib tblite libvori libbqb
 compiler: GCC version 14.3.1 20251022 (Red Hat 14.3.1-4)
 compiler target: cpuid   1002 (x86_avx2)
 compiler options:
   [...]
```

The script `install/bin/launch` alternatively runs a command within the CP2K environment without
sourcing `cp2k_env` in the current shell, and the script `install/bin/run_tests` starts a regression
test run, e.g.

```shell
/opt/cp2k/install/bin/launch cp2k.psmp -v
/opt/cp2k/install/bin/launch run_tests
```

Further options for `tests/do_regtest.py` can be appended to `run_tests`, e.g. `run_tests --help`.

#### Pros and Cons

The toolchain-based build is suitable for cases where only the (near-)minimal essential dependencies
are desired. Its reliance and interference with external package managers and internet connection is
also minimal, and as such it comes in more handy in an offline scenario.

The toolchain does not cover every optional dependency or feature combination, such as DLA-Future,
PEXSI, and optional SIRIUS features including NLCG. Its support for GPU-accelerated builds is also
limited. If these features are needed, the Spack-based build as detailed in the next section is the
more recommended method. In fact, due to difficulties in extending the toolchain for increasingly
sophisticated configurations involving nested dependencies, it _may_ be slimmed down or retired in
favor of the modern, well-maintained Spack workflow in the future.

```{warning}
For packages that depend on libtorch (NequIP/Allegro, DeePMD-kit, GauXC/Skala), the toolchain
installs a prebuilt libtorch when `--with-libtorch=install` (or simply `--with-libtorch`) is used.
That package is selected for a specific platform, and for a specific GPU and CUDA version, so it is
highly recommended to provide your own matching libtorch instead:

- `--with-libtorch=system` searches for an existing libtorch in the system paths, while
- `--with-libtorch=<path-to-libtorch>` uses a libtorch that you installed or built yourself.

Otherwise poor performance is expected and the calculation may even fail.

This only applies to the toolchain-based build. The [Spack-based build via
`make_cp2k.sh`](#spack-based-build-via-make_cp2ksh) installs a matching libtorch itself, so no
manual libtorch installation is needed there.
```

### Spack-based build via `make_cp2k.sh`

`make_cp2k.sh` installs the selected dependency stack with [Spack](https://spack.readthedocs.io) and
then configures, builds, and installs CP2K with CMake. It operates in `CP2K_ROOT`, the root of the
CP2K source tree.

Run the script with its default options to perform a full build including (almost) all features:

```shell
./make_cp2k.sh
```

For a minimal build from scratch, run:

```shell
./make_cp2k.sh -bd -df all
```

Based on which desired features can be added explicitly for building a tailored CP2K binary.

```shell
./make_cp2k.sh -bd -df all -ef libint2 -ef libxc -ef spglib -ef tblite
```

Use `./make_cp2k.sh --help` to display the complete list of options:

<details>

<summary>Click to see all options (version 3.0)</summary>

```
Usage: make_cp2k.sh [-ase ASE_VERSION]
                    [-bd | --build_deps]
                    [-bd_only | --build_deps_only]
                    [-bp | --build_path PATH]
                    [-bsl | --build_static_libcp2k]
                    [-bt | --build_type (Debug | Release | RelWithDebInfo)]
                    [-cc | --check_conventions]
                    [-cray]
                    [-cv | --cp2k_version (pdbg | psmp | sdbg | ssmp | ssmp-static)]
                    [-df | --disable | --disable_feature (all | FEATURE | PACKAGE | none)]
                    [-ef | --enable | --enable_feature (all | FEATURE | PACKAGE | none)]
                    [-fow | --fail_on_warnings]
                    [-gm | -gpu  | --gpu_model (<CUDA SM code> | P100 | V100 | T400 | A100 | H100 | H200 | GH200 | B200 |
                                                <AMD GPU target> | Mi50 | Mi100 | Mi250 | Mi300 | none)]
                    [-gromacs GROMACS_VERSION]
                    [-gv | --gcc_version (10 | 11 | 12 | 13 | 14 | 15 | 16)]
                    [-h | --help]
                    [-ip | --install_path PATH]
                    [-j #PROCESSES]
                    [-mpi | --mpi_mode (mpich | no | openmpi)]
                    [-ntcc | --no_test_cmake_config]
                    [-np | --num_packages #PACKAGES]
                    [-opencl]
                    [-pc | --print_config]
                    [-preset (asan | native-gnu-x86_64 | native-gnu-arm64 | native-intel | none)]
                    [-rc | --rebuild_cp2k]
                    [-si | --system_info]
                    [-sp | --spack_path PATH]
                    [-target | --spack_target (TARGET | host)]
                    [-t | --test "TESTOPTS"]
                    [-ta | --test_ase]
                    [-tc | --test_coverage]
                    [-tg | --test_gromacs]
                    [-tp | --test_performance "BENCHMARK_PROFILE"]
                    [-uc | --use_cache (folder | minio | no | none)]
                    [-ue | --use_externals]
                    [-v | --verbose]

Flags:
 -ase                  : Build CP2K with ASE support
 --build_deps          : Force a rebuild of all CP2K dependencies from scratch (removes the spack folder)
 --build_deps_only     : Rebuild ONLY the CP2K dependencies from scratch (removes the spack folder)
 --build_path          : Define the path in which the build folder is created (default: ${CP2K_ROOT})
 --build_static_libcp2k: Build a static CP2K library libcp2k.a instead of the default shared one libcp2k.so
 --build_type          : Set preferred CMake build type for CP2K (default: "Release")
 --check_conventions   : Check compliance with CP2K's coding conventions
 --cp2k_version        : CP2K version to be built (default: "psmp")
 -cray                 : Use Cray specific spack configuration
 --disable_feature     : Disable feature or package
 --enable_feature      : Enable feature or package (default: all)
 --fail_on_warnings    : Fail if the CMake configuration step of CP2K issues any warning
 --gcc_version         : Use the specified GCC version (default: automatically decided by spack)
                         On macOS, only the default GCC (16 or later) of the host is supported
 --gpu_model           : Select GPU model (default: none), i.e. an NVIDIA GPU (CUDA) or an AMD GPU (HIP/ROCm)
                         AMD GPUs require a ROCm installation in ROCM_PATH (default: /opt/rocm)
 -gromacs              : Build GROMACS with CP2K support
 --help                : Print this help information
 --install_path        : Define the CP2K installation path (default: ./install)
 -j                    : Maximum number of processes (CPU cores) used in parallel
                         (default: number of available CPU cores independent of OMP_NUM_THREADS)
 --mpi_mode            : Set preferred MPI mode (default: "mpich")
 --no_test_cmake_config: Skip the test of the installed CMake package config of CP2K (find_package(cp2k))
 --num_packages        : Maximum number of packages built by spack in parallel (default: 2)
 -opencl               : Enable the use of the Open Computing Language (OpenCL)
 -preset               : Use a CMake configure preset, see "cmake --list-presets" (default: native-gnu-arm64 on Arm64, otherwise native-gnu-x86_64)
 --print_config        : Print the resolved configuration (options.conf) as KEY=value lines to stdout
                         and quit without building anything (all other output goes to stderr)
 --rebuild_cp2k        : Rebuild CP2K: removes the build folder (default: no)
 --spack_path          : Define the path in which the spack folder with the CP2K dependencies is created
                         (default: the path defined by --build_path)
 --spack_target        : Build all CP2K dependencies for the Spack target TARGET (default: host), e.g. x86_64
                         for portable binaries (combine with "-preset none" for the CP2K build)
                         See "spack arch --known-targets" for the available targets
 --system_info         : Print information about the system (OS, hardware, tools) and quit,
                         e.g. to be included in a bug report
 --test                : Perform a regression test run after a successful build
 --test_ase            : Build and test CP2K with ASE support
 --test_coverage       : Analyse the code coverage and generate a coverage report
 --test_gromacs        : Build and test GROMACS with CP2K support
 --test_performance    : Perform a benchmark run after a successful build
 --use_cache           : Use a "folder", a "MinIO" object storage container (requires podman) or "no" cache
                         Set the environment variable SPACK_CACHE to specify the folder name, e.g.
                         SPACK_CACHE="file://${CP2K_ROOT}/spack_cache" (default)
                         The Spack bootstrap store is also kept in that folder
 --use_externals       : Use external packages installed on the host system. This results in much
                         faster build times, but it can also cause conflicts with outdated packages
                         pulled in from the host system, e.g. old python or gcc versions
 --verbose             : Write verbose output

Hints:
 - Remove the folder ${CP2K_ROOT}/build to (re)build CP2K from scratch
   (see also --rebuild_cp2k flag)
 - Remove the folder ${CP2K_ROOT}/spack to (re)build CP2K and all its dependencies from scratch
   (see also --build_deps flag)
 - The folder ${CP2K_ROOT}/install is updated after each successful run
 - Set the environment variable REPORT_LOG to a file name to write the output of the
   optional checks and tests (e.g. --check_conventions, --test) also to that file

Packages: all | ace | cosma | deepmd | dftd4 | dlaf | elpa | gauxc | greenx | hdf5 | libfci |
          libgint | libint2 | libsmeagol | libtorch | libvdwxc | libxs | mimic | openpmd | pexsi | plumed |
          prokyon | sirius | spfft | spglib | spla | tblite | trexio | vori 

Features: cray_pm_accel_energy | cusolver_mp | dbm_gpu | elpa_gpu | grid_gpu | libxc_gpu | fft_gpu |
          spla_gemm_offloading | unified_memory
```

</details><br>

```{note}
If the `-j` flag is not supplied, then the maximum number of processes is given by the number of available CPU
cores (e.g. limited by a container or a batch job), whereas the variable `OMP_NUM_THREADS` is ignored
```

By default, `make_cp2k.sh` creates and reuses a `spack/` directory under the `CP2K_ROOT`. It
contains the local Spack installation and dependency stack. Remove or rename it to rebuild all
dependencies from scratch; `--build_deps` and `--build_deps_only` provide the same behavior from the
script.

Compiled packages are also stored in a local cache, which significantly accelerates later dependency
builds. By default, this is the folder `spack_cache/` under the `CP2K_ROOT`, which also contains the
Spack bootstrap store; see `--use_cache` for the available cache backends.

(build-outside-of-cp2k-root)=

All these folders, the CMake build folder `build/`, and the installation folder `install/` can also
be created outside of the `CP2K_ROOT`, e.g. with

```shell
export SPACK_CACHE="file:///work/spack_cache"
./make_cp2k.sh --spack_path /work/deps --build_path /work/cp2k --install_path /work/cp2k/install
```

`SPACK_CACHE` requires `file://` followed by the absolute path of the folder, i.e. three slashes in
total, whereas the paths of the three options can also be relative to the current working directory.

The dependencies are then located in `/work/deps/spack` and CP2K is built in `/work/cp2k/build`. Use
the same flags and the same `SPACK_CACHE` for each subsequent run. Note that `--build_deps` and
`--rebuild_cp2k` remove the whole installation folder, i.e. `--install_path` should not point to a
folder which contains other files.

At the beginning of each run, `make_cp2k.sh` prints information about the system, i.e. the operating
system, the environment (e.g. container, Cray, or batch job), the CPU, the memory, the versions and
paths of the tools needed for the build (bash, Python, GNU compilers, CMake, Make, and Git), and the
available disk space in the build path, the home folder, and the temporary folder. The flag
`--system_info` (`-si`) prints only this information and quits without checking the prerequisites or
building anything:

```shell
./make_cp2k.sh -si
```

Please include this output when reporting a build problem.

#### GPU builds

The flag `--gpu_model` (`-gpu`) enables the GPU acceleration of CP2K and of the dependencies
supporting it. NVIDIA GPUs are selected by their model name or CUDA SM code and require a CUDA
toolkit (`nvcc`), e.g.

```shell
./make_cp2k.sh -gpu A100
```

AMD GPUs are selected by their model name (`Mi50`, `Mi100`, `Mi250`, or `Mi300`) or their AMD GPU
target (e.g. `gfx942`). They require a ROCm installation in `ROCM_PATH` (default: `/opt/rocm`), e.g.
of a ROCm container image, whose packages are employed by Spack as external packages, i.e. ROCm is
not built by Spack:

```shell
./make_cp2k.sh -gpu Mi300
```

#### Portable builds

By default, Spack builds all dependencies for the CPU of the host, and the CMake preset compiles
CP2K with `-march=native` (`-mcpu=native` on Arm64). Such binaries may fail on older CPUs, e.g. on
another node type of a cluster. The flag `--spack_target` (`-target`) selects another Spack target
for all dependencies, e.g. the generic target `x86_64`, and `-preset none` builds CP2K without
architecture-specific flags:

```shell
./make_cp2k.sh -target x86_64 -preset none
```

The available targets are listed by `spack arch --known-targets`. All dependencies get a new hash
for another target and are thus rebuilt, unless a binary cache provides them for that target. The
target of an existing Spack environment is not changed. Use `--build_deps` (`-bd`) to rebuild the
dependencies after changing the target.

(native-build-on-macos)=

#### Native build on macOS

`make_cp2k.sh` also builds CP2K natively on macOS with Apple Silicon. Since `gcc` and `g++` of macOS
are Apple Clang and the BSD tools of macOS are not GNU compatible, the GNU compilers and GNU tools
have to be installed first, together with a recent `bash` and Python (the `python3` of macOS is too
old for Spack), e.g. with [Homebrew](https://brew.sh):

```shell
brew install gcc make gpatch cmake gnu-sed bash python wget xz
```

The commands `gcc`, `g++`, and `gfortran` have to refer to the GNU compilers of the same version.
Homebrew installs `gfortran`, but only `gcc-<version>` and `g++-<version>`, thus create links named
`gcc` and `g++` to these in a folder that precedes `/usr/bin` in the `PATH`, e.g.
`/opt/homebrew/bin`. Likewise, prepend `/opt/homebrew/opt/gnu-sed/libexec/gnubin` to the `PATH` for
GNU sed. `make_cp2k.sh` checks these prerequisites and prints a hint if one is missing.

On macOS, GCC 16 or later is required, because older GCC versions fail to compile the C++ headers of
the current macOS SDK. Only this default GCC of the host is used for CP2K and all its dependencies,
even if other GCC versions are installed (e.g. `gcc@14` from Homebrew), since several GCC versions
known to Spack make the concretization of the dependencies explode. Thus, the flag `-gv` accepts
only the version of the default GCC on macOS.

On Arm64 (macOS and Linux `aarch64`), the CMake preset `native-gnu-arm64` is used by default.

On macOS, LibTorch is built with GCC for the CPU only, i.e. without Metal (MPS) support. This
applies also to DeePMD-kit and GauXC, which use LibTorch.

MPICH selects the libfabric provider `sockets` by default on macOS, whose spinning progress threads
slow down concurrent MPI runs drastically, e.g. during a regression test run. Therefore, the script
`install/bin/launch` (and the file `cp2k_env` of a toolchain build with MPICH) sets
`FI_PROVIDER=tcp`, unless `FI_PROVIDER` is already defined. Set `export FI_PROVIDER=tcp` also when
running CP2K with MPICH on macOS in other ways.

#### Build steps and configuration files

`make_cp2k.sh` performs the build in four steps. Only the first step is part of `make_cp2k.sh`
itself, the other steps are separate scripts in the folder `tools/make_cp2k`:

1. `make_cp2k.sh` parses the flags, checks the settings, removes folders if requested (`-bd`,
   `-rc`), and writes the resolved configuration to `install/config/options.conf`.
1. `build_deps.sh` builds the CP2K dependencies with Spack if needed and writes
   `install/config/deps.conf`.
1. `build_cp2k.sh` configures, builds, and installs CP2K with CMake and writes
   `install/config/build.conf`.
1. `test_cmake_config.sh` tests the installed CMake package config of CP2K (`find_package(cp2k)`),
   unless it is skipped with `--no_test_cmake_config`. `check_conventions.sh`, `run_regtests.sh`,
   `test_coverage.sh`, `test_performance.sh`, `build_gromacs.sh`, and `build_ase.sh` perform the
   optional checks, tests, and builds requested by the flags. `build_gromacs.sh` and `build_ase.sh`
   run their tests with `test_gromacs.sh` and `test_ase.sh`.

The step scripts read their settings only from the configuration files passed as arguments. These
files contain `KEY=value` lines, and `unset KEY` lines for unset variables. The resolved
configuration can be inspected without building anything using the flag `--print_config`, which
writes only the configuration to stdout:

```shell
./make_cp2k.sh -cv ssmp -df all -ef libxc --print_config > options.conf
```

A single step can also be re-run on its own, e.g. a rebuild of CP2K after changing the source code:

```shell
tools/make_cp2k/build_cp2k.sh install/config/options.conf install/config/deps.conf
```

```{note}
The way Spack resolves a dependency stack is very different from that in a toolchain-based build;
even with the same set of libraries intended to be freshly installed and linked to CP2K, the package
download and disk usage can still make an overall difference.
```

The CP2K built with Spack can be started with the launcher script `install/bin/launch`. Suppose
`CP2K_ROOT` is `/opt/cp2k`, then a version check goes as follows.

```shell
/opt/cp2k/install/bin/launch cp2k.psmp -v
```

#### Testing

To run a regression test immediately after a successful build, add `-t` or `--test` followed by test
options surrounded by double quotes (`"TESTOPTS"`). The test options will be passed to the script
`tests/do_regtest.py` as arguments.

```shell
./make_cp2k.sh --test "--maxtasks 16 --flagslow"
# Alternatively: in case no options are needed, use an empty quote string
./make_cp2k.sh --test ""
```

Alternatively, the script `install/bin/run_tests` produced after a successful build can be used to
start a regression test later. The script prints usage examples at the end of a successful run.

#### ASE/CP2K

CP2K (>2026.2) can be built and tested with support for the
[Atomic Simulation Environment (ASE)](https://ase.gitlab.io/ase/index.html) using

```shell
./make_cp2k.sh -bd --test_ase
```

A Dockerfile for building ASE/CP2K within a container with `podman` is also available. A usage
example is given in the header of that
[Dockerfile](https://raw.githubusercontent.com/cp2k/cp2k/refs/heads/master/tools/docker/Dockerfile.test_spack_ase).

By default, ASE/CP2K is built using the ASE [master branch](https://gitlab.com/ase/ase/).
Alternatively, the ASE version can be specified explicitly using the `-ase` flag

```shell
./make_cp2k.sh -bd -ase 3.29.0 --test_ase
```

but note that the current CP2K development works only with the ASE master branch.

The ASE tests can be rerun later without rebuilding using

```shell
./tools/make_cp2k/test_ase.sh install/bin/launch
```

(build-gromacs-cp2k)=

#### GROMACS/CP2K QM/MM

The latest supported [GROMACS release](https://manual.gromacs.org/) (currently v2026.3) for
GROMACS/CP2K QM/MM simulations can be built and tested with

```shell
./make_cp2k.sh -bd --test_gromacs
```

for CP2K versions newer than v2026.2. Other (older) GROMACS versions can be built and tested with

```shell
./make_cp2k.sh -bd -gromacs v2025.2 --test_gromacs
```

The GROMACS/CP2K QM/MM test can be rerun later without rebuilding using

```shell
./tools/make_cp2k/test_gromacs.sh install/bin/launch
```

A Dockerfile for building GROMACS/CP2K within a container with `podman` is also available. A usage
example is given in the header of that
[Dockerfile](https://raw.githubusercontent.com/cp2k/cp2k/refs/heads/master/tools/docker/Dockerfile.test_spack_gromacs).

## CMake configuration options

Both toolchain and Spack utilize CMake configurations automatically for convenience after preparing
the dependencies. Many of these options allow for CP2K to be built with support of a linked library;
refer to the technologies section for details together with description of available dependencies.

Here are some other important general options you may want to know:

- `-S {Source}` Specifies the path to source tree that contains the `src` directory and the
  `CMakeLists.txt` file. With `CP2K_ROOT` as the working directory, simply use `-S .` for it.
- `-B {Build}` Specifies the path to build. CMake is typically run *out-of-tree* in a separate
  `build/` directory under the `CP2K_ROOT`, corresponding to the `-B build` usage. Note that any
  in-source build or build in any directory with a `CMakeLists.txt` file is strictly *forbidden*.
- `-G {Generator}` Specifies which type of build files would be generated. Default is
  `Unix Makefiles`, which generates a GNU Makefile and allows you to build with running `make` in
  the build directory. For GPU-accelerated builds, it is strongly advised to use `Ninja` as
  generator, which is also used by `make_cp2k.sh`; in this case, please ensure that Ninja is
  installed on your host system.
- `-DCMAKE_BUILD_TYPE` Valid values are `Release` (default) and `Debug` (enables debug settings and
  generates `pdbg` or `sdbg` instead of `psmp` or `ssmp`; recommended for development).
- `-DCMAKE_INSTALL_PREFIX` Specifies the installation path.
- `-DCMAKE_INSTALL_LIBDIR` Specifies the library path under the installation path. The default is
  defined by CMake's `GNUInstallDirs` module and is dependent on the host system and architecture.
  Both toolchain `build_cp2k.sh` and Spack-based `make_cp2k.sh` set `-DCMAKE_INSTALL_LIBDIR=lib` for
  convenience, while an install from [package manager distributions](./distributions) respects the
  `GNUInstallDirs` convention.
- `-DBUILD_SHARED_LIBS` Specifies if shared libraries (e.g. `libcp2k.so`) will be built. Default is
  `ON`, suitable for [pycp2k integration](../technologies/python.md#installation); if set to `OFF`,
  static libraries (e.g. `libcp2k.a`) will be built instead.
- `-DCMAKE_POSITION_INDEPENDENT_CODE` Specifies if position-independent code is enabled.

Along with some options with CP2K:

- `-DCP2K_USE_EVERYTHING` Enables all dependencies or not.
- `-DCP2K_DATA_DIR` Specifies the location of the data for basis sets, pseudopotentials, etc. Any
  data filename specified in the CP2K input without absolute path will be interpreted as under this
  directory, which CP2K prioritizes when attempting to retrieve the data. It should *always* be
  specified as an absolute path. It is created by copying over the existing `data` directory to the
  location during installation. Default is `share/cp2k/data` under `-DCMAKE_INSTALL_PREFIX`.
- `-DCP2K_INSTALL_UNITTESTS` Specifies whether to build and install unit-test executables. Default
  is `ON`, which also generates a list `unit_tests_{version}.txt` alongside the executables to be
  picked up in subsequent [regtesting](../development/regtesting).
- `-DCP2K_ENABLE_CONSISTENCY_CHECKS` Only used to ensure consistency between existing source files
  and known filenames in a [dashboard test](https://dashboard.cp2k.org/archive/misc/index.html).
- `-DCP2K_USE_CRAY_PM_ENERGY` Enables power monitoring on Cray systems.
- `-DCP2K_USE_CRAY_PM_ACCEL_ENERGY` Enables power monitoring of accelerators on Cray systems.
- `-DCP2K_USE_DBCSR_CONFIG` Make dbcsr cmake options (`DBCSR_USE_BLA`) available.

The options above do not cover architecture- and compiler-specific optimization profiles. Instead,
they are handled by [CMake presets](https://cmake.org/cmake/help/latest/manual/cmake-presets.7.html)
as defined in `CMakePresets.json`. For instance, the preset `native-gnu-x86_64` applies the flag
`-march=native` to the GNU compilers (namely `gfortran`, `gcc`, `g++`; use `--help=target` on any of
these, say `gfortran --help=target`, for more information on the flag) via `CMAKE_{LANG}_FLAGS`
variables. It will produce binary executables that are optimized against the *host* machine by
detecting and utilizing the appropriate native CPU instruction sets on the target x86_64
architecture. (Again, be careful on a HPC server where login node and computing node are distinct!)

Currently available CMake presets are listed with the command `cmake -S . --list-presets` under the
`CP2K_ROOT`; the `native-*` ones are more relevant to practical use, while others are meant for
specific developer instrumentation. For non-native optimization, just fall back to the preset `none`
which does not apply any extraneous compiler flags.

### Example

The following example builds CP2K on a x86_64 machine with native optimization in GNU compilers,
also enabling CUDA acceleration for Nvidia A100 GPUs and a few optional dependencies:

```bash
cd {CP2K_ROOT}
mkdir build/
cmake -S . -B build --preset native-gnu-x86_64 \
    -GNinja \
    -DCMAKE_INSTALL_PREFIX=install \
    -DCMAKE_INSTALL_LIBDIR=lib \
    -DCP2K_USE_MPI=ON \
    -DCP2K_USE_LIBXC=ON \
    -DCP2K_USE_LIBINT2=ON \
    -DCP2K_USE_SPGLIB=ON \
    -DCP2K_USE_ELPA=ON \
    -DCP2K_USE_SPLA=ON \
    -DCP2K_USE_SIRIUS=ON \
    -DCP2K_USE_COSMA=ON \
    -DCP2K_USE_ACCEL=CUDA \
    -DCP2K_WITH_GPU=A100

cmake --build build -j 32
cmake --install build
```

```{tip}
The commands `cmake --build build -j 32` and `cmake --install build` can be replaced by a single
command `cmake --build build --target install -j 32`.
```

Two directories will be created under `CP2K_ROOT` in this procedure.

- `build/` (name determined by CMake `-B` or `--build` options) contains the CMake build tree and
  cache. It can be preserved for future rebuilds of CP2K with the same configuration. It can also be
  removed after installation in order to save disk space or to make way for reconfiguring and
  rebuilding from scratch; either the CMake command `cmake --build build --target clean` or the
  generic `rm -r build/` will work.
- `install/` (name determined by `-DCMAKE_INSTALL_PREFIX`) contains the installed CP2K files. Unlike
  `build/`, `install/` must be kept in place as it includes several important subdirectories:
  - `bin` for binary executables and soft links;
  - `include` for module files and headers;
  - `lib` or `lib64` (name determined by `-DCMAKE_INSTALL_LIBDIR`) for libraries; and
  - `share` for some other files such as basis data (`-DCP2K_DATA_DIR`).

Binary executables under `install/bin/` include the main `cp2k.psmp` program, some auxiliary tools
like `graph.psmp`, and with `-DCP2K_INSTALL_UNITTESTS=ON`, a number of unit tests `*_unittest.psmp`.

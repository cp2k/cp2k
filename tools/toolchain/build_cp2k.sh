#!/bin/bash -e

# shellcheck disable=all

[ "${BASH_SOURCE[0]}" ] && SCRIPT_NAME="${BASH_SOURCE[0]}" || SCRIPT_NAME=$0
SCRIPT_DIR="$(cd "$(dirname "$SCRIPT_NAME")" && pwd -P)"

TOOLCHAIN_ROOTDIR="${PWD}"
# Exit this script if it is not called from the ./tools/toolchain directory
if [ "${TOOLCHAIN_ROOTDIR}" != "${SCRIPT_DIR}" ]; then
  cat << EOF
ERROR: Incorrect execution location.
The absolute path of the build_cp2k.sh script is at:
  ${SCRIPT_DIR}
Actual working directory where it is currently called:
  ${TOOLCHAIN_ROOTDIR}
Please enter the absolute path above before executing the build_cp2k.sh script
so that subsequent scripts can be found and files can be placed correctly.
EOF
  exit 1
fi
TOOLCHAIN_SCRIPTS_DIR="${TOOLCHAIN_ROOTDIR}/scripts"
source "${TOOLCHAIN_SCRIPTS_DIR}/tool_kit.sh"

# ====================== Parameter parsing ======================
CP2K_ROOT=$(cd "${TOOLCHAIN_ROOTDIR}/../.." && pwd)
CMAKE_INSTALL_PREFIX=${CP2K_ROOT}/install
DEBUG_BUILD="__FALSE__"
BUILD_JOBS="$(get_nprocs)"
BUILD_SHARED_LIBS="ON"
DRY_RUN="__FALSE__"
REBUILD_ONLY="__FALSE__"
PREFIX_SET="__FALSE__"
PRESET_SET="__FALSE__"
CMAKE_PRESET=""
DEBUG_SET="__FALSE__"
BUILD_STATIC_SET="__FALSE__"

# Return the absolute path of the installation prefix which may not exist yet
prefix_path() {
  if [ -e "$1" ]; then
    real_path "$1"
  elif [[ "$1" == /* ]]; then
    echo "$1"
  else
    echo "${PWD}/$1"
  fi
}

show_help() {
  cat << EOF
Usage: $(basename "$0") [OPTIONS]

Generate CMake options from the toolchain configuration and build CP2K.
CP2K is built and installed with tools/make_cp2k/build_cp2k.sh which requires
Ninja (installed by default by install_cp2k_toolchain.sh) and creates the scripts
<prefix>/bin/launch and <prefix>/bin/run_tests.

Options:
  -h, --help            Show this help message and exit
  -j N, -jN             Number of parallel build jobs
  --prefix=<path>       Set CMAKE_INSTALL_PREFIX (also: --prefix <path>)
                        (default is ${CP2K_ROOT}/install)
  --dry-run             Show generated CMake options only and then exit
  --preset=<name>       Use a CMake configure preset (also: --preset <name>)
                        See "cmake -S ${CP2K_ROOT} --list-presets"
  --debug               Build debug version of CP2K (-DCMAKE_BUILD_TYPE=Debug)
  --build-static        Set -DBUILD_SHARED_LIBS=OFF (default is ON)
  --rebuild-only        Skip CMake configuration and only rebuild/install CP2K
                        from the existing build directory. This requires a
                        previous successful run without --rebuild-only and does
                        not regenerate cp2k_env, launch, and run_tests. The build
                        uses the generator of the existing build directory and
                        thus does not require Ninja.
EOF
}

while [ $# -ge 1 ]; do
  case "$1" in
    -j | --prefix | --preset)
      if [ $# -lt 2 ] || [ -z "$2" ]; then
        echo "ERROR: No argument found for option: $1"
        show_help
        exit 1
      fi
      ;;
  esac
  case "$1" in
    --dry-run)
      DRY_RUN="__TRUE__"
      ;;
    --rebuild-only)
      REBUILD_ONLY="__TRUE__"
      ;;
    -j)
      BUILD_JOBS="$2"
      shift
      ;;
    -j[0-9]*)
      BUILD_JOBS="${1#-j}"
      ;;
    --prefix=*)
      PREFIX_SET="__TRUE__"
      CMAKE_INSTALL_PREFIX="$(prefix_path "${1#--prefix=}")"
      ;;
    --prefix)
      PREFIX_SET="__TRUE__"
      CMAKE_INSTALL_PREFIX="$(prefix_path "$2")"
      shift
      ;;
    --preset=*)
      CMAKE_PRESET="${1#--preset=}"
      if [ ! -z "${CMAKE_PRESET}" ]; then
        PRESET_SET="__TRUE__"
      fi
      ;;
    --preset)
      CMAKE_PRESET="$2"
      if [ ! -z "${CMAKE_PRESET}" ]; then
        PRESET_SET="__TRUE__"
      fi
      shift
      ;;
    --debug)
      DEBUG_SET="__TRUE__"
      DEBUG_BUILD="__TRUE__"
      ;;
    --build-static)
      BUILD_STATIC_SET="__TRUE__"
      BUILD_SHARED_LIBS="OFF"
      ;;
    -h | --help)
      show_help
      exit 0
      ;;
    *)
      echo "ERROR: Unknown option: $1"
      show_help
      exit 1
      ;;
  esac
  shift
done

if [ "${REBUILD_ONLY}" = "__TRUE__" ]; then
  if [ "${DRY_RUN}" = "__TRUE__" ] ||
    [ "${PREFIX_SET}" = "__TRUE__" ] ||
    [ "${PRESET_SET}" = "__TRUE__" ] ||
    [ "${DEBUG_SET}" = "__TRUE__" ] ||
    [ "${BUILD_STATIC_SET}" = "__TRUE__" ]; then
    cat << EOF
ERROR: "--rebuild-only" cannot be used together with options that affect CMake configuration.
Please run this script without "--rebuild-only" if you want to change CMake settings.
EOF
    exit 1
  fi
elif [ "${PRESET_SET}" = "__FALSE__" ]; then
  echo "No CMake preset is specified; default to \"none\"."
  CMAKE_PRESET="none"
fi

# ====================== Pre-checks ======================
# Require complete source tree
# A minimum working environment for this script should be as follows (assuming out-of-tree build not required):
# cp2k                                  <- variable ${CP2K_ROOT}; CMake option -S
# ├── CMakeLists.txt                    <- file to be parsed for generating cmake options
# ├── cmake                             <- directory containing CMake files
# ├── data                              <- CP2K data directory; CMake option -DCP2K_DATA_DIR
# ├── build                             <- to-be-created; CMake option -B or --build
# ├── install                           <- to-be-created; CMake option -DCMAKE_INSTALL_PREFIX
# |   ├── bin                           <- CP2K binaries will be installed here
# |   ├── include                       <- CP2K header and module files will be installed here
# |   ├── lib                           <- CP2K library files will be installed here; CMake option -DCMAKE_INSTALL_LIBDIR
# |   └── share                         <- Other files such as CP2K data
# ├── src                               <- CP2K source code directory
# └── tools
#     └── toolchain                     <- working directory; variable ${TOOLCHAIN_ROOTDIR}
#         ├── build_cp2k.sh             <- this script
#         ├── install_cp2k_toolchain.sh <- script being executed before calling this script
#         ├── scripts                   <- directory with toolchain scripts; ${TOOLCHAIN_SCRIPTS_DIR}
#         │   └── tool_kit.sh
#         └── install                   <- directory with installed dependencies; ${TOOLCHAIN_INSTALL_DIR}
#             ├── setup                 <- * file to be used for building CP2K
#             ├── toolchain.conf        <- * file to be parsed for generating cmake options
#             └── toolchain.env         <- * file to be parsed for generating cmake options (MPI_F08)
#
if [ -d "${CP2K_ROOT}/src" ]; then
  echo "Root directory of CP2K with source code is found as ${CP2K_ROOT}"
  echo "(path is exported to variable \${CP2K_ROOT})."
else
  report_error ${LINENO} "\${CP2K_ROOT} does not have subdirectory src."
fi
if [ -f "${CP2K_ROOT}/CMakeLists.txt" ] && [ -r "${CP2K_ROOT}/CMakeLists.txt" ]; then
  echo "\${CP2K_ROOT}/CMakeLists.txt exists; will be parsed for CMake options."
else
  report_error ${LINENO} "\${CP2K_ROOT}/CMakeLists.txt cannot be found or read."
fi
if [ -d "${CP2K_ROOT}/data" ]; then
  echo "Data directory ${CP2K_ROOT}/data is found."
else
  report_error ${LINENO} "Data directory \${CP2K_ROOT}/data cannot be found."
fi

# Require finished toolchain
source "${TOOLCHAIN_ROOTDIR}/toolchain_settings"
if [ ! -f "${TOOLCHAIN_INSTALL_DIR}/setup" ]; then
  echo "Error: Toolchain is not installed. Please run ./install_cp2k_toolchain.sh first."
  exit 1
fi

# Disallow combination of installing toolchain outside the source tree and CP2K under the source tree
if [ "${REBUILD_ONLY}" != "__TRUE__" ] &&
  [ "${TOOLCHAIN_INSTALL_DIR}" != "${TOOLCHAIN_ROOTDIR}"/install ] &&
  [[ ${CMAKE_INSTALL_PREFIX} == ${CP2K_ROOT}/* ]]; then
  echo
  cat << EOF
ERROR: You toolchain installation is outside the source tree but the install
prefix of CP2K is under the source tree, which is disallowed by this script.
The script will now abort; please manually set "--prefix" to a proper path.
EOF
  exit 1
fi

# ====================== Configure & Build ======================
# Load toolchain environment (required for with_xxx variables)
source "${TOOLCHAIN_INSTALL_DIR}/setup"
source "${TOOLCHAIN_INSTALL_DIR}/toolchain.conf"

# Generate cmake options for compiling cp2k
CMAKE_OPTIONS="-DCMAKE_INSTALL_LIBDIR=lib"
CMAKE_OPTIONS+=" -DBUILD_SHARED_LIBS=${BUILD_SHARED_LIBS}"
if [[ ${CMAKE_INSTALL_PREFIX} == ${CP2K_ROOT}/* ]]; then
  CMAKE_OPTIONS+=" -DCP2K_DATA_DIR=${CP2K_ROOT}/data"
fi
if [ "${DEBUG_BUILD}" = "__TRUE__" ]; then
  CMAKE_OPTIONS+=" -DCMAKE_BUILD_TYPE=Debug"
fi
# Toolchain packages (with_<package>) and their CP2K CMake options (CP2K_USE_<option>). Packages
# without such an option, e.g. compilers, MPI, math libraries, FFTW, ScaLAPACK, DBCSR, Eigen, GSL,
# pugixml, fmt, GMP, SpFFT (via SIRIUS), and libwignernj (mandatory), are not listed. MiMiC (mcl)
# is handled separately.
TOOLCHAIN_CMAKE_OPTIONS="
  ace:ACE
  cosma:COSMA
  cusolvermp:CUSOLVER_MP
  deepmd:DEEPMD
  dftd4:DFTD4
  elpa:ELPA
  gauxc:GAUXC
  greenx:GREENX
  hdf5:HDF5
  libfci:LIBFCI
  libgint:LIBGINT
  libint:LIBINT2
  libsmeagol:LIBSMEAGOL
  libtorch:LIBTORCH
  libvdwxc:LIBVDWXC
  libvori:VORI
  libxc:LIBXC
  libxs:LIBXS
  libxsmm:LIBXSMM
  plumed:PLUMED
  prokyon:PROKYON
  sirius:SIRIUS
  skala_ftorch:SKALA_FTORCH
  spglib:SPGLIB
  spla:SPLA
  tblite:TBLITE
  trexio:TREXIO"
if [ -n "$(grep -- "--install-all" "${TOOLCHAIN_ROOTDIR}/toolchain_settings")" ]; then
  CMAKE_OPTIONS+=" -DCP2K_USE_EVERYTHING=ON -DCP2K_USE_DLAF=OFF -DCP2K_USE_PEXSI=OFF -DCP2K_USE_OPENPMD=OFF -DCP2K_USE_TACO=OFF"
  # If MPI is disabled, set "CP2K_USE_MPI" to "OFF"
  if [ "${mpi_mode}" = "no" ]; then
    CMAKE_OPTIONS+=" -DCP2K_USE_MPI=OFF"
  fi
  # Some options that should be specially considered:
  # MiMic-MCL (MiMiC Communication Library)
  if [ "${with_mcl}" = "__DONTUSE__" ]; then
    CMAKE_OPTIONS+=" -DCP2K_USE_MIMIC=OFF"
  fi
  # Disable the CP2K options of all packages not provided by the toolchain
  for package_option in ${TOOLCHAIN_CMAKE_OPTIONS}; do
    var_name="with_${package_option%%:*}"
    if [ "${!var_name:-__DONTUSE__}" = "__DONTUSE__" ]; then
      CMAKE_OPTIONS+=" -DCP2K_USE_${package_option##*:}=OFF"
    fi
  done
else
  # If MPI is used, set "CP2K_USE_MPI" to "ON"
  if [ "${mpi_mode}" != "no" ]; then
    CMAKE_OPTIONS+=" -DCP2K_USE_MPI=ON -DCP2K_USE_MPI_F08=ON"
  fi
  # Some options that should be specially considered:
  # MiMic-MCL (MiMiC Communication Library)
  if [ "${with_mcl}" != "__DONTUSE__" ]; then
    CMAKE_OPTIONS+=" -DCP2K_USE_MIMIC=ON"
  fi
  # Enable the CP2K options of all packages provided by the toolchain
  for package_option in ${TOOLCHAIN_CMAKE_OPTIONS}; do
    var_name="with_${package_option%%:*}"
    if [ "${!var_name:-__DONTUSE__}" != "__DONTUSE__" ]; then
      CMAKE_OPTIONS+=" -DCP2K_USE_${package_option##*:}=ON"
    fi
  done
fi
# Additional feature of SIRIUS
if [ "${with_sirius}" = "__INSTALL__" ]; then
  CMAKE_OPTIONS+=" -DCP2K_USE_SIRIUS_VCSQNM=ON"
  if [ "${with_tblite}" != "__DONTUSE__" ]; then
    CMAKE_OPTIONS+=" -DCP2K_USE_SIRIUS_DFTD3=ON -DCP2K_USE_SIRIUS_DFTD4=ON"
  elif [ "${with_dftd4}" != "__DONTUSE__" ]; then
    CMAKE_OPTIONS+=" -DCP2K_USE_SIRIUS_DFTD4=ON"
  fi
fi
# If GPU acceleration is used, add the option about GPU acceleration
if [ "${ENABLE_CUDA}" = "__TRUE__" ]; then
  CMAKE_OPTIONS+=" -DCP2K_USE_ACCEL=CUDA -DCP2K_WITH_GPU=${GPU_VER}"
  if [ "${with_cusolvermp}" != "__DONTUSE__" ]; then
    CMAKE_OPTIONS+=" -DCP2K_USE_CUSOLVER_MP=ON"
  fi
elif [ "${ENABLE_HIP}" = "__TRUE__" ]; then
  CMAKE_OPTIONS+=" -DCP2K_USE_ACCEL=HIP -DCP2K_WITH_GPU=${GPU_VER}"
elif [ "${ENABLE_OPENCL}" = "__TRUE__" ]; then
  CMAKE_OPTIONS+=" -DCP2K_USE_ACCEL=OPENCL"
fi

# Set build directory
BUILD_DIR="${CP2K_ROOT}/build"

log_cmake() {
  printf '%s\n' "$@" | tee -a cmake.log
}
log_build() {
  printf '%s\n' "$@" | tee -a build.log
}

if [ "${REBUILD_ONLY}" != "__TRUE__" ]; then
  [ -f "cmake.log" ] && rm -f cmake.log
  # Show CMake options
  log_cmake "Generated CMake flags:"
  for flag in ${CMAKE_OPTIONS}; do
    log_cmake "   ${flag}"
  done
fi

if [ "${DRY_RUN}" = "__TRUE__" ]; then
  cat << EOF
Since you run this script with \"--dry-run\", it now exits.
To build CP2K, drop off this flag and re-run this script.
EOF
  exit 0
fi

# The build with tools/make_cp2k/build_cp2k.sh requires Ninja
if [ "${REBUILD_ONLY}" != "__TRUE__" ] &&
  ! command -v ninja > /dev/null 2>&1; then
  cat << EOF
ERROR: Ninja was not found, but it is required for building CP2K with this script.
Either re-run the toolchain installation with the additional flag
  ./install_cp2k_toolchain.sh ... --with-ninja=install
or install Ninja with the package manager of your system (e.g. package ninja-build).
EOF
  exit 1
fi

rm -f build.log

if [ "${REBUILD_ONLY}" = "__TRUE__" ]; then
  # Check if cmake_install.cmake exists
  CMAKE_INSTALL_FILE="${BUILD_DIR}/cmake_install.cmake"
  if [ ! -r "${CMAKE_INSTALL_FILE}" ]; then
    cat << EOF
ERROR: "--rebuild-only" was requested, but no CMake install script was found:
  ${CMAKE_INSTALL_FILE}
This usually means that CMake configuration/generation has not completed successfully.
Please run this script once successfully without "--rebuild-only" first.
EOF
    exit 1
  fi
  # Detect CMAKE_INSTALL_PREFIX from cmake_install.cmake
  CMAKE_INSTALL_PREFIX="$(sed -n \
    's/^[[:space:]]*set(CMAKE_INSTALL_PREFIX[[:space:]]*"\(.*\)")[[:space:]]*$/\1/p' \
    "${CMAKE_INSTALL_FILE}" | head -n 1)"
  if [ -z "${CMAKE_INSTALL_PREFIX}" ]; then
    cat << EOF
ERROR: Could not determine CMAKE_INSTALL_PREFIX from:
  ${CMAKE_INSTALL_FILE}
Please run this script once successfully without "--rebuild-only" first.
EOF
    exit 1
  fi
  # Check if cp2k_env exists under CMAKE_INSTALL_PREFIX
  if [ ! -f "${CMAKE_INSTALL_PREFIX}/cp2k_env" ]; then
    cat << EOF
ERROR: "--rebuild-only" was requested, but the CP2K environment file was not found:
  ${CMAKE_INSTALL_PREFIX}/cp2k_env
This mode does not regenerate cp2k_env.
Please run this script once successfully without "--rebuild-only" first.
EOF
    exit 1
  fi

  log_build "Skipping CMake configuration because \"--rebuild-only\" was requested."
  log_build "Reusing existing build directory:"
  log_build "  ${BUILD_DIR}"
  log_build "Using existing CP2K environment file:"
  log_build "  ${CMAKE_INSTALL_PREFIX}/cp2k_env"
  log_build "==================== Building CP2K ======================="
  log_build "Parallel jobs: ${BUILD_JOBS}"
  set -o pipefail
  cmake --build "${BUILD_DIR}" --target install -j "${BUILD_JOBS}" 2>&1 | tee -a build.log
  echo "=========================================================="
else
  # Configure, build, and install CP2K, and create the scripts launch and run_tests.
  # Configuration warnings for developers are not turned into errors, since the
  # toolchain setup exports <PKG>_ROOT variables (see CMake policy CMP0144).
  "${CP2K_ROOT}"/tools/make_cp2k/build_cp2k.sh \
    --build_dir "${BUILD_DIR}" \
    --cmake_args "${CMAKE_OPTIONS}" \
    --install_prefix "${CMAKE_INSTALL_PREFIX}" \
    --jobs "${BUILD_JOBS}" \
    --preset "${CMAKE_PRESET}" \
    --setup "${TOOLCHAIN_INSTALL_DIR}/setup" \
    --no_werror_dev
fi

# Export variable for CMake options to cp2k_env file
if [ "${REBUILD_ONLY}" != "__TRUE__" ]; then
  echo "#!/bin/bash" > "${CMAKE_INSTALL_PREFIX}/cp2k_env"
  # Detect module environment and write it to cp2k_env if exists
  LOADEDMODULES_AT_BUILD="${LOADEDMODULES-}"
  if [ -n "${LOADEDMODULES_AT_BUILD}" ]; then
    printf "Detected module environment; writing to cp2k_env.\n\n"
    printf 'module load %s\n' "${LOADEDMODULES_AT_BUILD//:/ }" \
      >> "${CMAKE_INSTALL_PREFIX}/cp2k_env"
  fi
  cat << EOF >> "${CMAKE_INSTALL_PREFIX}/cp2k_env"
source ${TOOLCHAIN_INSTALL_DIR}/setup
prepend_path PATH "${CMAKE_INSTALL_PREFIX}/bin"
prepend_path LD_LIBRARY_PATH "${CMAKE_INSTALL_PREFIX}/lib"
prepend_path PKG_CONFIG_PATH "${CMAKE_INSTALL_PREFIX}/lib/pkgconfig"
prepend_path CMAKE_PREFIX_PATH "${CMAKE_INSTALL_PREFIX}"
EOF
  # The libfabric provider "sockets" selected by default by MPICH on macOS runs a spinning
  # progress thread for each MPI rank, which slows down concurrent CP2K runs drastically
  if [ "$(uname -s)" = "Darwin" ] && [ "${mpi_mode}" = "mpich" ]; then
    echo 'export FI_PROVIDER=${FI_PROVIDER:-tcp}' >> "${CMAKE_INSTALL_PREFIX}/cp2k_env"
  fi
  cat << EOF
Done! Installed binaries are now available in: ${CMAKE_INSTALL_PREFIX}/bin
EOF
else
  cat << EOF
Note: "--rebuild-only" was used, so the installation path and the existing CP2K
environment file were not affected.
EOF
fi

cat << EOF

Please always source this script to load CP2K environment before running CP2K:
  source ${CMAKE_INSTALL_PREFIX}/cp2k_env

EOF
if [ -x "${CMAKE_INSTALL_PREFIX}/bin/launch" ]; then
  cat << EOF
Alternatively, the script launch runs a command within the CP2K environment, e.g.
  ${CMAKE_INSTALL_PREFIX}/bin/launch cp2k --version

It is suggested to run regtests after installation:
  ${CMAKE_INSTALL_PREFIX}/bin/launch run_tests
Further options for tests/do_regtest.py can be appended to run_tests.
EOF
else
  cat << EOF
It is suggested to run regtests after installation:
  ${CP2K_ROOT}/tests/do_regtest.py ${CMAKE_INSTALL_PREFIX}/bin psmp
Run \`${CP2K_ROOT}/tests/do_regtest.py --help\` for help message.
EOF
fi
cat << EOF

If you want to clean the build cache (except cached CMake files) after
installation, run:
  cmake --build "${BUILD_DIR}" --target clean
EOF

#EOF

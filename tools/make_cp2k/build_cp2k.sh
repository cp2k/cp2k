#!/usr/bin/env bash
#
# build_cp2k.sh: CMake configuration, build, and installation of CP2K
#
# Usage: build_cp2k.sh CONFIG_FILE...
#        build_cp2k.sh [OPTIONS]
#
# This script is used for both the Spack-based and the toolchain-based CP2K builds:
#
#  - With configuration files (options.conf and deps.conf written by make_cp2k.sh
#    and build_deps.sh), the settings are taken from these files and the Spack
#    environment with the CP2K dependencies is activated (step 3 of make_cp2k.sh).
#    After the installation, the environment of the CP2K binaries is set up
#    (launch, run_tests, and for psmp run_benchmarks scripts) and the settings
#    provided by the CP2K build are written to CONFIG_PATH/build.conf.
#  - Without configuration files, CP2K is configured, built, and installed with
#    the settings given by the flags. After the installation, the launch,
#    run_tests, and for psmp run_benchmarks scripts are created which source
#    the setup file, e.g. for a toolchain build:
#
#      build_cp2k.sh --setup /opt/cp2k-toolchain/install/setup \
#                    --preset native-gnu-x86_64 --install_prefix /opt/cp2k \
#                    --cmake_args "-DCP2K_USE_EVERYTHING=ON -DCP2K_USE_DLAF=OFF"
#      /opt/cp2k/bin/launch run_tests
#
# The flags cannot be combined with configuration files.

# shellcheck disable=SC2154 # the variables are defined by the configuration files

set -uo pipefail

CP2K_ROOT_DIR="$(realpath "$(dirname "$(realpath "${BASH_SOURCE[0]}")")/../..")"

# shellcheck source=/dev/null
source "${CP2K_ROOT_DIR}/tools/make_cp2k/common.sh"

print_usage() {
  echo "Usage: $(basename "${0}") CONFIG_FILE..."
  echo "       $(basename "${0}") [OPTIONS]"
  echo ""
  echo "Options (only without configuration files):"
  echo " -b, --build_dir DIR       : CMake build folder (default: ${CP2K_ROOT_DIR}/build)"
  echo " -c, --cmake_args ARGS     : Further CMake arguments as one string, e.g. \"-DCP2K_USE_MPI=OFF -DCP2K_USE_LIBXC=ON\""
  echo "                             (\${VAR} references are expanded after sourcing the setup file)"
  echo " -i, --install_prefix DIR  : CMake installation prefix (default: ${CP2K_ROOT_DIR}/install)"
  echo " -j, --jobs N              : Number of parallel build jobs (default: $(get_num_cores))"
  echo "                             which is also the number of parallel regression test tasks used by run_tests"
  echo " -p, --preset NAME         : CMake configure preset (default: none)"
  echo " -s, --setup FILE          : Source FILE to set up the environment, e.g. the toolchain setup file"
  echo " -t, --test_opts OPTS      : Further options for tests/do_regtest.py as one string used by the script"
  echo "                             <install_prefix>/bin/run_tests, e.g. \"--keepalive --timeout 400\""
  echo " -cr, --ci_report          : Report failures with Summary: and Status: lines and copy the build log"
  echo "                             <build_dir>/ninja.log to /workspace/artifacts if the build fails (for the CP2K CI)"
  echo " -fow, --fail_on_warnings  : Fail if the CMake configuration step issues any warning"
  echo " -ni, --no_install         : Skip the installation step and only link the data folder to"
  echo "                             <install_prefix>/share/cp2k/data (binaries remain in <build_dir>/bin"
  echo "                             and the scripts launch, run_tests, and run_benchmarks are not created)"
  echo " -nwd, --no_werror_dev     : Do not treat CMake developer warnings as errors (default: -Werror=dev)"
  echo " -q, --quiet               : Write the build output only to <build_dir>/ninja.log and print only"
  echo "                             the end of the log if the build fails"
  echo " -v, --verbose             : Print the full compiler and linker command lines"
  echo " -h, --help                : Print this help information"
}

if (($# == 0)); then
  echo "ERROR: Neither configuration files nor flags specified"
  print_usage
  exit 1
fi

# Parse the flags
BUILD_DIR=""
CI_REPORT="no"
CMAKE_ARGS=""
CMAKE_PRESET_FLAG=""
CONFIG_FILES=()
FAIL_ON_WARNINGS="no"
FLAGS_FOUND="no"
INSTALL_DIR=""
JOBS=""
NO_INSTALL="no"
QUIET="no"
SETUP_FILE=""
TEST_OPTS=""
VERBOSE_BUILD="no"
WERROR_DEV="yes"
while (($# > 0)); do
  case "${1}" in
    -b | --build_dir | -c | --cmake_args | -i | --install_prefix | -j | --jobs | -p | --preset | \
      -s | --setup | -t | --test_opts)
      if (($# < 2)) || [[ -z "${2}" ]]; then
        echo "ERROR: No argument found for flag \"${1}\""
        exit 1
      fi
      case "${1}" in
        -b | --build_dir) BUILD_DIR="${2}" ;;
        -c | --cmake_args) CMAKE_ARGS="${2}" ;;
        -i | --install_prefix) INSTALL_DIR="${2}" ;;
        -j | --jobs) JOBS="${2}" ;;
        -p | --preset) CMAKE_PRESET_FLAG="${2}" ;;
        -s | --setup) SETUP_FILE="${2}" ;;
        -t | --test_opts) TEST_OPTS="${2}" ;;
      esac
      FLAGS_FOUND="yes"
      shift 2
      ;;
    -cr | --ci_report | -fow | --fail_on_warnings | -ni | --no_install | -nwd | --no_werror_dev | -q | --quiet | -v | --verbose)
      case "${1}" in
        -cr | --ci_report) CI_REPORT="yes" ;;
        -fow | --fail_on_warnings) FAIL_ON_WARNINGS="yes" ;;
        -ni | --no_install) NO_INSTALL="yes" ;;
        -nwd | --no_werror_dev) WERROR_DEV="no" ;;
        -q | --quiet) QUIET="yes" ;;
        -v | --verbose) VERBOSE_BUILD="yes" ;;
      esac
      FLAGS_FOUND="yes"
      shift 1
      ;;
    -h | --help)
      print_usage
      exit 0
      ;;
    -*)
      echo "ERROR: Unknown flag \"${1}\" found"
      print_usage
      exit 1
      ;;
    *)
      CONFIG_FILES+=("${1}")
      shift 1
      ;;
  esac
done

# Print an error message and also the Summary and Status lines for the CP2K CI if requested
report_failure() {
  echo -e "\nERROR: ${1}"
  if [[ "${CI_REPORT}" == "yes" ]]; then
    echo -e "\nSummary: ${2}"
    echo -e "Status: FAILED\n"
  fi
}

# Expand the ${VAR} references in the given string without evaluating anything else
expand_variables() {
  local string="${1}" name
  while [[ "${string}" =~ \$\{([A-Za-z_][A-Za-z0-9_]*)\} ]]; do
    name="${BASH_REMATCH[1]}"
    if [[ ! -v ${name} ]]; then
      echo "ERROR: The variable ${name} referenced in \"${1}\" is not set" >&2
      return 1
    fi
    string="${string//"\${${name}}"/${!name}}"
  done
  echo "${string}"
}

if ((${#CONFIG_FILES[@]} > 0)); then
  if [[ "${FLAGS_FOUND}" == "yes" ]]; then
    echo "ERROR: The flags cannot be combined with configuration files"
    print_usage
    exit 1
  fi
  load_config "${CONFIG_FILES[@]}"
  activate_spack_env
  spack env status
  set_cmake_werror_flags
  NINJA_OUTPUT_FLAG="${VERBOSE_FLAG}"
else
  # Set up the environment for a build without configuration files
  if [[ -n "${SETUP_FILE}" ]]; then
    if [[ ! -f "${SETUP_FILE}" ]]; then
      echo "ERROR: The setup file ${SETUP_FILE} was not found"
      exit 1
    fi
    # The setup file is not necessarily safe for unset variables
    set +u
    # shellcheck source=/dev/null
    source "${SETUP_FILE}"
    set -u
  fi
  if [[ -n "${JOBS}" ]] && [[ ! "${JOBS}" =~ ^[1-9][0-9]*$ ]]; then
    echo "ERROR: Invalid number of build jobs \"${JOBS}\" (flag --jobs)"
    exit 1
  fi
  CMAKE_ARGS="$(expand_variables "${CMAKE_ARGS}")" || exit 1
  read -ra CMAKE_ARGV <<< "${CMAKE_ARGS}"
  if [[ -n "${CMAKE_PRESET_FLAG}" ]]; then
    CMAKE_ARGV=(--preset "${CMAKE_PRESET_FLAG}" "${CMAKE_ARGV[@]}")
  fi
  if [[ "${WERROR_DEV}" == "yes" ]]; then
    set_cmake_werror_flags
  else
    CMAKE_WERROR_FLAGS=()
  fi
  # The variable names used by the build and installation steps below
  CP2K_ROOT="${CP2K_ROOT_DIR}"
  CMAKE_BUILD_PATH="${BUILD_DIR:-${CP2K_ROOT_DIR}/build}"
  INSTALL_PREFIX="${INSTALL_DIR:-${CP2K_ROOT_DIR}/install}"
  NUM_PROCS="${JOBS:-$(get_num_cores)}"
  if [[ "${VERBOSE_BUILD}" == "yes" ]]; then
    NINJA_OUTPUT_FLAG="--verbose"
  else
    NINJA_OUTPUT_FLAG="--quiet"
  fi
  # Record the CP2K revision when building from a source tree without git metadata
  if [[ -n "${GIT_COMMIT_SHA:-}" ]]; then
    echo "git:${GIT_COMMIT_SHA::7}" > "${CP2K_ROOT_DIR}"/REVISION
  fi
fi

### Build CP2K ###

# On macOS, the CP2K binaries cannot rely on LD_LIBRARY_PATH (ignored) or DYLD_LIBRARY_PATH (removed
# by the System Integrity Protection when a system binary like /bin/bash starts) to find libcp2k.
# Thus, they get a run path to the CP2K library folder instead. The bundled fypp is used, since
# CMake runs fypp with the Python found by FindPython which may lack the module of a system fypp
# (e.g. from Homebrew).
if [[ "$(uname -s)" == "Darwin" ]]; then
  IS_DARWIN="yes"
  CMAKE_DARWIN_ARGS=(-DCMAKE_INSTALL_RPATH="@loader_path/../lib"
    -DFYPP_EXECUTABLE="${CP2K_ROOT}/tools/build_utils/fypp")
else
  IS_DARWIN="no"
  CMAKE_DARWIN_ARGS=()
fi

# This file records the CMake arguments of the last successful configuration step of a build with
# configuration files (make_cp2k.sh) and allows to decide if that configuration can be reused
CMAKE_CONFIG_STAMP="${CMAKE_BUILD_PATH}/make_cp2k_cmake_args.txt"

if ((${#CONFIG_FILES[@]} == 0)); then
  # CMake configuration step from scratch for a build without configuration files
  echo -e "\n*** Configuring CP2K ***\n"
  mkdir -p "${CMAKE_BUILD_PATH}"
  # Invalidate a CMake configuration from a build with configuration files (see below)
  rm -f "${CMAKE_CONFIG_STAMP}"
  cmake -S "${CP2K_ROOT}" -B "${CMAKE_BUILD_PATH}" --fresh \
    -GNinja \
    -DCMAKE_INSTALL_PREFIX="${INSTALL_PREFIX}" \
    "${CMAKE_DARWIN_ARGS[@]}" \
    "${CMAKE_ARGV[@]}" \
    "${CMAKE_WERROR_FLAGS[@]}" |&
    tee "${CMAKE_BUILD_PATH}/cmake.log"
  EXIT_CODE=${PIPESTATUS[0]}
  if ((EXIT_CODE != 0)); then
    report_failure "The CMake configuration step failed with the error code ${EXIT_CODE}" "CMake failed"
    exit "${EXIT_CODE}"
  fi
  if [[ "${FAIL_ON_WARNINGS}" == "yes" ]] && grep -A5 'CMake Warning' "${CMAKE_BUILD_PATH}/cmake.log"; then
    report_failure "The CMake configuration step issued warnings" "Found CMake warnings"
    exit 1
  fi
else
  # Assemble the CMake configuration arguments for a build with configuration files
  # The CP2K binaries find their libraries via LD_LIBRARY_PATH on Linux, which is ignored on macOS.
  # On macOS, CMake would also prefer other compilers like flang (e.g. from Homebrew) to gfortran,
  # thus the GNU compilers checked by make_cp2k.sh are selected explicitly.
  # Some Spack packages have install names relative to the run path (@rpath), thus the binaries get
  # also a run path to the Spack view. CMAKE_INSTALL_RPATH_USE_LINK_PATH does not add it, since the
  # Spack view is located within the CP2K source tree.
  # The libraries of PyTorch are located in the Python site-packages folder. TorchConfig.cmake would
  # prefer the libraries and the Caffe2 package of a PyTorch of the host (e.g. from Homebrew), which
  # is built with Apple clang and does not link with GCC. Thus, the PyTorch of Spack is searched first
  # and its library folder is also added to the run path. It is added already to the run path of the
  # build, because the path is too long to be inserted into small binaries by the installation.
  if [[ "${IS_DARWIN}" == "yes" ]]; then
    CMAKE_DARWIN_RPATH="@loader_path/../lib;${SPACK_ROOT}/opt/spack/view/lib"
    CMAKE_TORCH_ARGS=()
    if [[ -f "${Torch_DIR:-}/TorchConfig.cmake" ]]; then
      TORCH_PREFIX="$(realpath "${Torch_DIR}/../../..")"
      CMAKE_DARWIN_RPATH+=";${TORCH_PREFIX}/lib"
      CMAKE_TORCH_ARGS=(-DCMAKE_PREFIX_PATH="${TORCH_PREFIX}"
        -DCMAKE_BUILD_RPATH="${TORCH_PREFIX}/lib")
    fi
    # GauXC searches for Accelerate and MKL before OpenBLAS on macOS, which causes CMake warnings.
    # The option is only set if GauXC is used, since CMake would warn about an unused variable otherwise.
    CMAKE_GAUXC_ARGS=()
    if [[ "${CMAKE_FEATURE_FLAGS}" != *"-DCP2K_USE_GAUXC=OFF"* ]] &&
      [[ "${CMAKE_FEATURE_FLAGS}" =~ -DCP2K_USE_(EVERYTHING|GAUXC)=ON ]]; then
      CMAKE_GAUXC_ARGS=(-DBLAS_PREFERENCE_LIST="OpenBLAS")
    fi
    CMAKE_PLATFORM_ARGS=("${CMAKE_DARWIN_ARGS[@]}"
      "${CMAKE_TORCH_ARGS[@]}"
      "${CMAKE_GAUXC_ARGS[@]}"
      -DCMAKE_INSTALL_RPATH="${CMAKE_DARWIN_RPATH}"
      -DCMAKE_C_COMPILER="$(command -v gcc)"
      -DCMAKE_CXX_COMPILER="$(command -v g++)"
      -DCMAKE_Fortran_COMPILER="$(command -v gfortran)")
  else
    CMAKE_PLATFORM_ARGS=(-DCMAKE_SKIP_RPATH="ON")
  fi
  case "${CP2K_VERSION}" in
    pdbg | psmp | sdbg | ssmp)
      # shellcheck disable=SC2206 # word splitting of the feature flags is intended
      CMAKE_CONFIG_ARGS=(--preset "${CMAKE_PRESET}"
        -GNinja
        -DBUILD_SHARED_LIBS="${BUILD_SHARED_LIBS}"
        -DCMAKE_BUILD_TYPE="${CP2K_BUILD_TYPE}"
        -DCMAKE_Fortran_COMPILER_LAUNCHER="${Fortran_COMPILER_LAUNCHER}"
        -DCMAKE_INSTALL_PREFIX="${INSTALL_PREFIX}"
        -DCMAKE_INSTALL_LIBDIR="lib"
        -DCMAKE_INSTALL_MESSAGE="${INSTALL_MESSAGE}"
        "${CMAKE_PLATFORM_ARGS[@]}"
        -DCMAKE_VERBOSE_MAKEFILE="${VERBOSE_MAKEFILE}"
        ${CMAKE_FEATURE_FLAGS}
        ${CMAKE_CUDA_FLAGS}
        "${CMAKE_WERROR_FLAGS[@]}")
      ;;
    ssmp-static)
      # Find some static libraries in advance
      LIBOPENBLAS=$(find -L "${SPACK_ROOT}"/opt/spack/view -name libopenblas.a)
      OPENBLAS_INCLUDE_DIR="$(
        dirname "$(find -L "${SPACK_ROOT}"/opt/spack/view -name cblas.h -print -quit)"
      )"
      LIBM="$(find /usr -name libm.a 2> /dev/null)"
      # shellcheck disable=SC2206 # word splitting of the feature flags is intended
      CMAKE_CONFIG_ARGS=(--preset "${CMAKE_PRESET}"
        -GNinja
        -DBUILD_SHARED_LIBS="OFF"
        -DCMAKE_BUILD_TYPE="${CP2K_BUILD_TYPE}"
        -DCMAKE_EXE_LINKER_FLAGS="-static"
        -DCMAKE_FIND_LIBRARY_SUFFIXES=".a"
        -DCMAKE_INSTALL_PREFIX="${INSTALL_PREFIX}"
        -DCMAKE_INSTALL_LIBDIR="lib"
        -DCMAKE_INSTALL_MESSAGE="${INSTALL_MESSAGE}"
        "${CMAKE_PLATFORM_ARGS[@]}"
        -DCMAKE_VERBOSE_MAKEFILE="${VERBOSE_MAKEFILE}"
        -DCP2K_BLAS_VENDOR="OpenBLAS"
        -DCP2K_BLAS_INCLUDE_DIRS="${OPENBLAS_INCLUDE_DIR}"
        -DCP2K_BLAS_LINK_LIBRARIES="${LIBOPENBLAS};${LIBM}"
        -DCP2K_LAPACK_LINK_LIBRARIES="${LIBOPENBLAS};${LIBM}"
        ${CMAKE_FEATURE_FLAGS}
        "${CMAKE_WERROR_FLAGS[@]}")
      ;;
    *)
      echo "ERROR: Unknown CP2K version ${CP2K_VERSION} specified"
      exit 1
      ;;
  esac
  # Reuse an existing CMake configuration only if it was successfully generated with the same arguments
  # after the last build of the CP2K dependencies. Otherwise, e.g. after a failed configuration step,
  # a build without configuration files like a toolchain build, or rebuilt dependencies (the cached
  # library paths of CMake would still refer to the previous installations of the dependencies),
  # the CMake configuration step is performed from scratch.
  DEPS_MARKER="${SPACK_BUILD_PATH:-}/BUILD_DEPENDENCIES_COMPLETED"
  if [[ -f "${CMAKE_BUILD_PATH}/build.ninja" ]] && [[ -f "${CMAKE_CONFIG_STAMP}" ]] &&
    [[ "$(< "${CMAKE_CONFIG_STAMP}")" == "$(printf "%s\n" "${CMAKE_CONFIG_ARGS[@]}")" ]] &&
    ! [[ -n "${SPACK_BUILD_PATH:-}" && "${DEPS_MARKER}" -nt "${CMAKE_CONFIG_STAMP}" ]]; then
    echo -e "\n*** Reusing the CMake configuration in ${CMAKE_BUILD_PATH} ***"
  else
    if [[ -d "${CMAKE_BUILD_PATH}" ]]; then
      echo -e "\nINFO: The CMake configuration in ${CMAKE_BUILD_PATH} is missing, incomplete, or outdated"
      echo -e "      (e.g. the CP2K dependencies were rebuilt after it was generated)"
      echo -e "      and will be regenerated from scratch"
    fi
    echo -e "\n*** Configuring CP2K ***\n"
    mkdir -p "${CMAKE_BUILD_PATH}"
    rm -f "${CMAKE_CONFIG_STAMP}"
    cmake -S "${CP2K_ROOT}" -B "${CMAKE_BUILD_PATH}" --fresh "${CMAKE_CONFIG_ARGS[@]}" |&
      tee "${CMAKE_BUILD_PATH}/cmake.log"
    EXIT_CODE=${PIPESTATUS[0]}
    if ((EXIT_CODE != 0)); then
      echo "ERROR: The CMake configuration step failed with the error code ${EXIT_CODE}"
      echo "       You can try to remove the build folder with 'rm -rf build' and re-run"
      echo "       or even start the whole CP2K installation from scratch with the \"-bd\" flag"
      exit "${EXIT_CODE}"
    fi
    # The configuration stamp is not written, thus a re-run checks the warnings again
    if [[ "${FAIL_ON_WARNINGS:-no}" == "yes" ]] && grep -A5 'CMake Warning' "${CMAKE_BUILD_PATH}/cmake.log"; then
      echo -e "\nERROR: The CMake configuration step issued warnings"
      echo -e "\nSummary: Found CMake warnings"
      echo -e "Status: FAILED\n"
      exit 1
    fi
    # It is almost impossible to avoid that shared libraries are pulled in
    # when the CP2K dependencies are built and thus just change all shared
    # to static libraries hoping that these are also available
    if [[ "${CP2K_VERSION}" == "ssmp-static" ]]; then
      sed -E -e "s/\.so/.a/g" -i "${CMAKE_BUILD_PATH}"/build.ninja
    fi
    printf "%s\n" "${CMAKE_CONFIG_ARGS[@]}" > "${CMAKE_CONFIG_STAMP}"
  fi
fi

# CMake build step (VERBOSE is removed from the environment, since cmake --build switches
# to verbose mode if the environment variable VERBOSE is defined independent of its value)
echo -e "\n*** Compiling CP2K ***\n"
if [[ "${QUIET}" == "yes" ]]; then
  env -u VERBOSE cmake --build "${CMAKE_BUILD_PATH}" --parallel "${NUM_PROCS}" -- "${NINJA_OUTPUT_FLAG}" &> "${CMAKE_BUILD_PATH}"/ninja.log
else
  env -u VERBOSE cmake --build "${CMAKE_BUILD_PATH}" --parallel "${NUM_PROCS}" -- "${NINJA_OUTPUT_FLAG}" |& tee "${CMAKE_BUILD_PATH}"/ninja.log
fi
EXIT_CODE=${PIPESTATUS[0]}
if ((EXIT_CODE != 0)); then
  if [[ "${QUIET}" == "yes" ]]; then
    tail -n 500 "${CMAKE_BUILD_PATH}"/ninja.log
  fi
  if [[ "${CI_REPORT}" == "yes" ]]; then
    mkdir -p /workspace/artifacts
    cp "${CMAKE_BUILD_PATH}"/ninja.log /workspace/artifacts/
  fi
  report_failure "The CMake build step failed with the error code ${EXIT_CODE}" "Compilation failed"
  exit "${EXIT_CODE}"
fi

# Only link the data folder to the installation prefix if the installation is skipped,
# since CP2K looks for its data files in <install_prefix>/share/cp2k/data by default
if [[ "${NO_INSTALL}" == "yes" ]]; then
  if [[ ! -e "${INSTALL_PREFIX}"/share/cp2k/data ]]; then
    mkdir -p "${INSTALL_PREFIX}"/share/cp2k
    ln -s "${CP2K_ROOT}"/data "${INSTALL_PREFIX}"/share/cp2k/data
  fi
  echo -e "\n*** CP2K was built in ${CMAKE_BUILD_PATH} without installation ***\n"
  exit 0
fi

# CMake install step
echo -e "\n*** Installing CP2K ***\n"
cmake --install "${CMAKE_BUILD_PATH}" |& tee "${CMAKE_BUILD_PATH}"/install.log
EXIT_CODE=${PIPESTATUS[0]}
if ((EXIT_CODE != 0)); then
  report_failure "The CMake installation step failed with the error code ${EXIT_CODE}" "Installation failed"
  exit "${EXIT_CODE}"
fi

### Set up the environment for the CP2K binaries ###

if ((${#CONFIG_FILES[@]} == 0)); then
  # Retrieve the settings for a build without configuration files from the installation and the environment
  VERSION=""
  for version in psmp pdbg ssmp sdbg; do
    if [[ -f "${INSTALL_PREFIX}/bin/cp2k.${version}" ]] && [[ ! -L "${INSTALL_PREFIX}/bin/cp2k.${version}" ]]; then
      VERSION="${version}"
      break
    fi
  done
  if [[ -z "${VERSION}" ]]; then
    report_failure "No CP2K binary cp2k.(psmp|pdbg|ssmp|sdbg) found in ${INSTALL_PREFIX}/bin" "Installation failed"
    exit 1
  fi
  if [[ "${VERSION}" =~ ^p ]] && mpiexec --version 2> /dev/null | grep -qE "Open MPI|OpenRTE"; then
    MPI_MODE="openmpi"
  else
    MPI_MODE="other"
  fi
  [[ -f /.dockerenv || -f /run/.containerenv ]] && IN_CONTAINER="yes" || IN_CONTAINER="no"
  CMAKE_PRESET="${CMAKE_PRESET_FLAG}"
  TESTOPTS="${TEST_OPTS}"
  RUN_TEST="no"
  # The launch script sources the setup file which provides PATH, LD_LIBRARY_PATH, and SKALA_MODEL
  if [[ -n "${SETUP_FILE}" ]]; then
    SETUP_LINE="source \"$(realpath "${SETUP_FILE}")\""
  else
    SETUP_LINE=""
  fi
  # The installed CP2K binaries have no RPATH for the CP2K library folder
  CP2K_LIB_PATH=""
  for libdir in lib lib64; do
    if compgen -G "${INSTALL_PREFIX}/${libdir}/libcp2k.*" > /dev/null; then
      CP2K_LIB_PATH="${CP2K_LIB_PATH:+${CP2K_LIB_PATH}:}${INSTALL_PREFIX}/${libdir}"
    fi
  done
  if [[ -n "${CP2K_LIB_PATH}" ]]; then
    SETUP_LINE="${SETUP_LINE:+${SETUP_LINE}
}export LD_LIBRARY_PATH=\"${CP2K_LIB_PATH}\${LD_LIBRARY_PATH:+:\${LD_LIBRARY_PATH}}\""
  fi
fi

# The following settings for the CP2K binaries are only needed for a build with configuration files
if ((${#CONFIG_FILES[@]} > 0)); then
  # Install Skala resource files if needed
  export SKALA_MODEL="(not available)"
  unset SKALA_CUDA_MODEL
  if spack location -i gauxc &> /dev/null; then
    GAUXC_PATH="share/gauxc/onedft_models"
    GAUXC_PREFIX="$(spack location -i gauxc)"
    GAUXC_MODEL_SOURCE_PATH="${GAUXC_PREFIX%/}/${GAUXC_PATH}"
    if [[ -d "${GAUXC_MODEL_SOURCE_PATH}" ]]; then
      GAUXC_MODEL_TARGET_PATH="${INSTALL_PREFIX%/}/${GAUXC_PATH}"
      mkdir -p "${GAUXC_MODEL_TARGET_PATH}"
      if compgen -G "${GAUXC_MODEL_SOURCE_PATH}/*.fun" > /dev/null; then
        cp "${GAUXC_MODEL_SOURCE_PATH}"/*.fun "${GAUXC_MODEL_TARGET_PATH}/"
      else
        echo -e "\nERROR: No GauXC model files found in source folder ${GAUXC_MODEL_SOURCE_PATH}"
        exit 1
      fi
      # Distinguish the CPU model (skala*.fun) from the CUDA model (skala*-cuda.fun).
      # Both match a plain skala* glob, so assign them to the dedicated variables
      # that CP2K expects: SKALA_MODEL for host and SKALA_CUDA_MODEL for device runs.
      shopt -s nullglob
      SKALA_MODEL_FILES=("${GAUXC_MODEL_TARGET_PATH}"/skala*.fun)
      shopt -u nullglob
      for skala_file in "${SKALA_MODEL_FILES[@]}"; do
        case "$(basename "${skala_file}")" in
          *-cuda.fun)
            export SKALA_CUDA_MODEL="${skala_file}"
            ;;
          *)
            export SKALA_MODEL="${skala_file}"
            ;;
        esac
      done
      if [[ "${SKALA_MODEL}" == "(not available)" ]]; then
        echo -e "\nERROR: Failed to resolve SKALA_MODEL in target path ${GAUXC_MODEL_TARGET_PATH}"
        exit 1
      fi
      if ((CUDA_SM_CODE > 0)) && [[ -z "${SKALA_CUDA_MODEL:-}" ]]; then
        echo -e "\nERROR: CUDA support is enabled but no SKALA_CUDA_MODEL file was found in ${GAUXC_MODEL_TARGET_PATH}"
        exit 1
      fi
    fi
  fi
  echo -e "\nSKALA_MODEL = ${SKALA_MODEL}"
  echo -e "SKALA_CUDA_MODEL = ${SKALA_CUDA_MODEL:-(not available)}"

  # Emit the Skala model exports for the generated environment scripts
  write_skala_model_exports() {
    echo "export SKALA_MODEL=\"${SKALA_MODEL}\""
    if [[ -n "${SKALA_CUDA_MODEL:-}" ]]; then
      echo "export SKALA_CUDA_MODEL=\"${SKALA_CUDA_MODEL}\""
    fi
  }

  # Collect and compress all log files when building within a container
  if [[ "${IN_CONTAINER}" == "yes" ]]; then
    if ! cat "${CMAKE_BUILD_PATH}"/cmake.log \
      "${CMAKE_BUILD_PATH}"/ninja.log \
      "${CMAKE_BUILD_PATH}"/install.log |
      gzip > "${CP2K_ROOT}"/build_cp2k.log.gz; then
      echo -e "\nERROR: The compressed log file generation failed"
      exit 1
    fi
  fi

  # Add CP2K lib folder to the LD_LIBRARY_PATH
  export LD_LIBRARY_PATH="${INSTALL_PREFIX}/lib:${LD_LIBRARY_PATH:-}"

  # Assemble search paths for libraries
  search_paths="${SPACK_ROOT}/opt/spack/view ${INSTALL_PREFIX}/lib"

  # Retrieve paths to all libraries needed by the CP2k binary (not needed on macOS which
  # has neither readelf nor ldconfig, since the binaries use run paths and absolute install names)
  [[ "${IS_DARWIN}" == "yes" ]] ||
    for library in $(readelf -d "${INSTALL_PREFIX}/bin/cp2k.${VERSION}" "${INSTALL_PREFIX}"/lib/libcp2k.* | awk '/NEEDED/{print $5}' | tr -d '[]' | sort | uniq); do
      # Search for missing library path
      if ! ldconfig -p | grep -qE "/${library}$"; then
        # shellcheck disable=SC2086
        library_with_path=$(find -L ${search_paths} -name "${library}" | tail -n 1)
        if [[ -n "${library_with_path}" ]]; then
          library_path="$(dirname "${library_with_path}")"
          case ":${LD_LIBRARY_PATH}:" in
            *":${library_path}:"*)
              ((VERBOSE > 1)) && echo "The library path ${library_path} is already present ... skipping"
              ;;
            *)
              LD_LIBRARY_PATH="${LD_LIBRARY_PATH:+${LD_LIBRARY_PATH}:}${library_path}"
              ((VERBOSE > 0)) && echo "The library path ${library_path} was appended to LD_LIBRARY_PATH"
              ;;
          esac
        fi
      fi
    done
  export LD_LIBRARY_PATH
  echo -e "\nLD_LIBRARY_PATH = \"${LD_LIBRARY_PATH}\""

  # Create an ld configuration file for CP2K because LD_LIBRARY_PATH is fragile
  if [[ "${IN_CONTAINER}" == "yes" ]]; then
    CP2K_LD_CONF_FILE="/etc/ld.so.conf.d/cp2k.conf"
  else
    CP2K_LD_CONF_FILE="${INSTALL_PREFIX}/bin/cp2k.conf"
  fi

  # Either read LD_LIBRARY_PATH from an existing configuration file or write a new one
  if [[ -f "${CP2K_LD_CONF_FILE}" ]]; then
    # Load LD_LIBRARY_PATH from an existing configuration file
    LD_LIBRARY_PATH="$(grep -E '^/' "${CP2K_LD_CONF_FILE}" | paste -sd ':' -)"
  else
    # Write LD_LIBRARY_PATH to a new configuration file
    echo "${LD_LIBRARY_PATH}" | tr ':' '\n' | grep '^/' > "${CP2K_LD_CONF_FILE}"
  fi

  export LD_LIBRARY_PATH
  SETUP_LINE="export LD_LIBRARY_PATH=\"${LD_LIBRARY_PATH}\""
else
  # The Skala model files are provided by the setup file
  write_skala_model_exports() { :; }
fi

# Create links to CP2K binaries
cd "${INSTALL_PREFIX}"/bin || exit 1
for binary in *."${VERSION}"; do
  if ! ln -sf "${binary}" "${binary%%."${VERSION}"}"; then
    echo "ERROR: The creation of a symbolic link for the binary ${binary} failed"
    exit
  fi
done
ln -sf cp2k."${VERSION}" cp2k_shell
cd "${CP2K_ROOT}" || exit 1

# Configure Open MPI environment for local CP2K runs
if [[ "${MPI_MODE}" == "openmpi" ]]; then
  OMPI_VARS="export OMPI_MCA_plm_rsh_agent=/bin/false PRTE_MCA_hwloc_default_binding_policy=none"
  if [[ "${IN_CONTAINER}" == "yes" ]]; then
    OMPI_VARS="${OMPI_VARS} OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1"
    OMPI_VARS="${OMPI_VARS} OMPI_MCA_mpi_yield_when_idle=1 OMPI_MCA_btl=self,sm OMPI_MCA_pml=ob1"
  fi
else
  OMPI_VARS=""
fi
export OMPI_VARS

# Configure MPICH environment for local CP2K runs on macOS: the libfabric provider
# "sockets" selected by default runs a spinning progress thread for each MPI rank,
# which slows down concurrent CP2K runs (e.g. the regression tests) by up to 7 times
MPICH_VARS=""
if [[ "$(uname -s)" == "Darwin" ]] && [[ "${VERSION}" =~ ^p ]] &&
  mpiexec --version 2> /dev/null | grep -q "HYDRA build details"; then
  MPICH_VARS="export FI_PROVIDER=\${FI_PROVIDER:-tcp}"
fi
export MPICH_VARS

# MPICH and OpenMPI have different flags for exporting environment variables to MPI ranks
if [[ "${MPI_MODE}" == "openmpi" ]]; then
  ENV_VAR_FLAG="-x"
else
  ENV_VAR_FLAG="-genv"
fi
export ENV_VAR_FLAG

# Install LSAN suppressions (only needed for dbg and ASAN binaries)
cp "${CP2K_ROOT}"/tools/spack/lsan.supp "${INSTALL_PREFIX}"/bin

# Assemble flags for running the regression tests
# Use the data folder of the CP2K binaries which is only installed for the default of CP2K_DATA_DIR
CP2K_DATA_PATH="$(sed -n 's/^CP2K_DATA_DIR:[A-Z]*=//p' "${CMAKE_BUILD_PATH}/CMakeCache.txt" 2> /dev/null)"
if [[ -z "${CP2K_DATA_PATH}" ]] || [[ "${CP2K_DATA_PATH}" == "default" ]]; then
  CP2K_DATA_PATH="${INSTALL_PREFIX}/share/cp2k/data"
fi
TESTOPTS="--cp2kdatadir ${CP2K_DATA_PATH}  --maxtasks ${NUM_PROCS} --workbasedir ${INSTALL_PREFIX}/regtesting ${TESTOPTS}"
export TESTOPTS

# Create launch script for environment setup
LAUNCH_SCRIPT="${INSTALL_PREFIX}"/bin/launch
export LAUNCH_SCRIPT
{
  cat << ***
#!/bin/bash
ulimit -c 0
# macOS does not allow an unlimited stack size (hard limit of about 64 MB)
ulimit -s unlimited 2> /dev/null || ulimit -s hard
export ASAN_OPTIONS="detect_leaks=1"
export LSAN_OPTIONS="suppressions=${INSTALL_PREFIX}/bin/lsan.supp"
${SETUP_LINE}
export PATH="${INSTALL_PREFIX}/bin:${INSTALL_PREFIX}/ase/bin:${PATH}"
export OMP_NUM_THREADS=\${OMP_NUM_THREADS:-2}
export OMP_STACKSIZE=256M
[[ -f ${INSTALL_PREFIX}/ase/config.ini ]] && export ASE_CONFIG_PATH="${INSTALL_PREFIX}/ase/config.ini"
[[ -f ${INSTALL_PREFIX}/bin/GMXRC ]] && source ${INSTALL_PREFIX}/bin/GMXRC
${OMPI_VARS}
${MPICH_VARS}
***
  write_skala_model_exports
  cat << ***
exec "\$@"
***
} > "${LAUNCH_SCRIPT}"
chmod 750 "${LAUNCH_SCRIPT}"

# Create shortcut for launching the CP2K regression tests
{
  cat << ***
#!/bin/bash
if [[ "${VERSION}" =~ ^(s|p)dbg$ ]] || [[ "${CMAKE_PRESET}" == "asan" ]]; then
  echo "ASAN_OPTIONS = \${ASAN_OPTIONS}"
  echo "LSAN_OPTIONS = \${LSAN_OPTIONS}"
fi
if command -v ldd > /dev/null; then
  ldd -- ${INSTALL_PREFIX}/bin/cp2k.${VERSION} 2>&1 | grep -E 'not ' | sort | uniq
fi
if [[ "${VERSION}" =~ ^p && -d /dev/shm ]]; then
  shm_kib=\$(df -Pk /dev/shm 2> /dev/null | awk 'NR == 2 {print \$4}')
  if [[ \$shm_kib =~ ^[0-9]+$ ]] && ((shm_kib < 1024 * 1024)); then
    echo "WARNING: Less than 1 GB shared memory is available for the MPI communication."
    echo "         Use --shm-size=1g for a container run with docker or podman"
  fi
fi
***
  write_skala_model_exports
  cat << ***
${CP2K_ROOT}/tests/do_regtest.py ${TESTOPTS} \$* ${INSTALL_PREFIX}/bin ${VERSION}
***
} > "${INSTALL_PREFIX}"/bin/run_tests
chmod 750 "${INSTALL_PREFIX}"/bin/run_tests

# Create shortcut for launching the CP2K benchmarks (only for psmp)
if [[ "${VERSION}" == "psmp" ]]; then
  if [[ "${IN_CONTAINER}" == "yes" ]]; then
    BENCHMARK_OUTPUT_DIR="/workspace/artifacts"
  else
    BENCHMARK_OUTPUT_DIR="${INSTALL_PREFIX}/performance_tests"
  fi
  cat << *** > "${INSTALL_PREFIX}"/bin/run_benchmarks
#!/bin/bash -e

# Usage: run_benchmarks [PROFILE]
#
# The benchmark profile openmp (default) runs each benchmark with 32 MPI ranks and with
# 32 OpenMP threads, whereas the profile cuda runs each benchmark with 2 MPI ranks and
# 3 OpenMP threads per rank using one GPU.

BENCHMARK_PROFILE=\${1:-openmp}
case "\$(echo "\${BENCHMARK_PROFILE}" | tr '[:upper:]' '[:lower:]')" in
  default | openmp)
    BENCHMARK_PROFILE="openmp"
    REQUIRED_PROCS=32
    ;;
  cuda*)
    BENCHMARK_PROFILE="cuda"
    REQUIRED_PROCS=6
    ;;
  *)
    echo "ERROR: Unknown benchmark profile \${BENCHMARK_PROFILE} specified (choose openmp or cuda)"
    exit 1
    ;;
esac

MAX_PROCS=\$(nproc --all 2> /dev/null || sysctl -n hw.ncpu)
if ((MAX_PROCS < REQUIRED_PROCS)); then
  echo -e "\nWARNING: \${REQUIRED_PROCS} CPU cores are needed for the benchmark profile \${BENCHMARK_PROFILE}, but only \${MAX_PROCS} seem to be available"
fi

run_benchmark_input() {
  set +e
  local omp_threads="\$1"
  local mpi_ranks="\$2"
  local input="\$3"
  local output="\$4"
  printf "Running %s with %s threads and %s ranks... " \
    "\${input}" "\${omp_threads}" "\${mpi_ranks}"
  if OMP_NUM_THREADS="\${omp_threads}" mpiexec -n "\${mpi_ranks}" cp2k.psmp "\${input}" >"\${output}" 2>&1; then
    echo "done."
  else
    echo "failed."
    echo
    [[ -f "\${output}" ]] && tail -n 100 "\${output}"
    echo
    echo "Summary: Running \${input} failed."
    echo "Status: FAILED"
    exit 0
  fi
  set -e
}

echo -e "\n============== CP2K Binary Flags ============="
CP2K_FLAGS=\$(cp2k.psmp --version | grep cp2kflags)
echo "\${CP2K_FLAGS}"

# Skip the Skala benchmarks if CP2K was built without Skala
skip_input() {
  if [[ "\$1" == skala_* ]] && [[ ! " \${CP2K_FLAGS} " =~ " skala " ]]; then
    echo -e "Skipping \$1 which requires a CP2K build with Skala.\n"
    return 0
  fi
  return 1
}

if [[ -x ${CP2K_ROOT}/tools/regtesting/check_inputs.py ]]; then
  echo -e "\n========== Checking Benchmark Inputs ========="
  if ! ${CP2K_ROOT}/tools/regtesting/check_inputs.py ${INSTALL_PREFIX}/bin/cp2k.psmp ${CP2K_ROOT}/benchmarks; then
    echo -e "\nSummary: Some benchmark inputs could not be parsed."
    echo -e "Status: FAILED\n"
    exit 0
  fi
fi

echo -e "\n========== Running Performance Test =========="
OUTPUT_DIR=${BENCHMARK_OUTPUT_DIR}
mkdir -p \${OUTPUT_DIR}
TIME_START=\$(date +%s)

BENCHMARKS=(
  "${CP2K_ROOT}/benchmarks/QS/H2O-64.inp"
  "${CP2K_ROOT}/benchmarks/QS/H2O-64_nonortho.inp"
  "${CP2K_ROOT}/benchmarks/QS_reference/w64PBE.inp"
  "${CP2K_ROOT}/benchmarks/QS_reference/w64SCAN.inp"
  "${CP2K_ROOT}/benchmarks/QS_reference/w64GAPW-SVP.inp"
  "${CP2K_ROOT}/benchmarks/QS_reference/skala_native_gapw.inp"
  "${CP2K_ROOT}/benchmarks/QS_reference/skala_native_gpw.inp"
  "${CP2K_ROOT}/benchmarks/QS_kp/ZnO.inp"
  "${CP2K_ROOT}/benchmarks/QS_single_node/H2O-hyb.inp"
  "${CP2K_ROOT}/benchmarks/QS_single_node/GW_PBE_4benzene.inp"
  "${CP2K_ROOT}/benchmarks/QS_single_node/RI-HFX_H2O-32.inp"
  "${CP2K_ROOT}/benchmarks/QS_single_node/RI-MP2_ammonia.inp"
  "${CP2K_ROOT}/benchmarks/QS_single_node/diag_cu144_broy.inp"
  "${CP2K_ROOT}/benchmarks/QS_single_node/bench_dftb.inp"
  "${CP2K_ROOT}/benchmarks/QS_single_node/dbcsr.inp"
  "${CP2K_ROOT}/benchmarks/QMMM/MQAE/MQAE_single_node.inp"
)

if [[ "\${BENCHMARK_PROFILE}" == "openmp" ]]; then
  echo 'Plot: name="total_timings_32omp", title="Total Timings with 32 OpenMP Threads", ylabel="time [s]"'
  echo 'Plot: name="total_timings_32mpi", title="Total Timings with 32 MPI Ranks", ylabel="time [s]"'
  echo ""
  for INPUT in "\${BENCHMARKS[@]}"; do
    INPUT_BASENAME=\$(basename "\${INPUT}")
    skip_input "\${INPUT_BASENAME}" && continue
    LABEL=\${INPUT_BASENAME%.*}
    OUTPUT_MPI="\${OUTPUT_DIR}/\${LABEL}_32mpi.out"
    OUTPUT_OMP="\${OUTPUT_DIR}/\${LABEL}_32omp.out"
    cd "\$(dirname "\${INPUT}")"
    run_benchmark_input 1 32 "\${INPUT_BASENAME}" "\${OUTPUT_MPI}"
    run_benchmark_input 32 1 "\${INPUT_BASENAME}" "\${OUTPUT_OMP}"
    echo ""
    ${CP2K_ROOT}/tools/docker/scripts/plot_performance.py \\
      "\${LABEL} with 32 OpenMP Threads" "\${LABEL}" "32omp" "\${OUTPUT_OMP}" \\
      "\${LABEL} with 32 MPI Ranks" "\${LABEL}" "32mpi" "\${OUTPUT_MPI}"
    echo ""
  done
else
  echo 'Plot: name="total_timings_6cpu_1gpu", title="Total Timings with 6 CPU Cores and 1 GPU", ylabel="time [s]"'
  echo ""
  export CUDA_VISIBLE_DEVICES=0
  for INPUT in "\${BENCHMARKS[@]}"; do
    INPUT_BASENAME=\$(basename "\${INPUT}")
    if [[ "\${INPUT_BASENAME}" == "H2O-hyb.inp" ]] || [[ "\${INPUT_BASENAME}" == "skala_native_gapw.inp" ]]; then
      continue # Has no GPU acceleration, yet.
    fi
    skip_input "\${INPUT_BASENAME}" && continue
    LABEL=\${INPUT_BASENAME%.*}
    OUTPUT="\${OUTPUT_DIR}/\${LABEL}_6cpu_1gpu.out"
    cd "\$(dirname "\${INPUT}")"
    run_benchmark_input 3 2 "\${INPUT_BASENAME}" "\${OUTPUT}"
    echo ""
    ${CP2K_ROOT}/tools/docker/scripts/plot_performance.py \\
      "\${LABEL} with 6 CPU Cores and 1 GPU" "\${LABEL}" "6cpu_1gpu" "\${OUTPUT}"
    echo ""
  done
fi

TIME_END=\$(date +%s)
DURATION=\$(printf "%i" \$(((TIME_END - TIME_START) / 60)))

echo -e "\nSummary: Performance test took \${DURATION} minutes."
echo -e "Status: OK\n"
***
  chmod 750 "${INSTALL_PREFIX}"/bin/run_benchmarks
fi

# Write the settings provided by the CP2K build
if ((${#CONFIG_FILES[@]} > 0)); then
  write_config LAUNCH_SCRIPT LD_LIBRARY_PATH SKALA_MODEL SKALA_CUDA_MODEL > "${CONFIG_PATH}/build.conf"
fi

# Print usage examples if no regression test run is requested
if [[ "${RUN_TEST}" != "yes" ]]; then
  if [[ "${IN_CONTAINER}" == "yes" ]] && ((${#CONFIG_FILES[@]} > 0)); then
    if ((CUDA_SM_CODE > 0)); then
      DEVICE_FLAG=" --device nvidia.com/gpu=all"
    elif [[ -n "${AMDGPU_TARGET:-}" ]]; then
      DEVICE_FLAG=" --device /dev/kfd --device /dev/dri"
    else
      DEVICE_FLAG=""
    fi
    echo ""
    echo "*** A regression test run can be launched with"
    echo "    podman run -it${DEVICE_FLAG} --rm ${IMAGE_TAG} run_tests"
    echo ""
    if [[ "${VERSION}" == @(sdbg|ssmp) ]]; then
      echo "*** A CP2K run using 2 OpenMP threads (default) can be launched with"
      echo "    podman run -it${DEVICE_FLAG} --rm ${IMAGE_TAG} cp2k ${CP2K_ROOT}/benchmarks/CI/H2O-32_md.inp"
    else
      echo "*** An MPI-parallel CP2K run using 2 OpenMP threads for each of the 4 MPI ranks can be launched with"
      echo "    podman run -it${DEVICE_FLAG} --rm ${IMAGE_TAG} mpiexec -n 4 ${ENV_VAR_FLAG} OMP_NUM_THREADS=2 cp2k ${CP2K_ROOT}/benchmarks/CI/H2O-32_md.inp"
    fi
  else
    echo ""
    echo "*** A regression test run can be launched with"
    echo "    ${LAUNCH_SCRIPT} run_tests"
    echo ""
    if [[ "${VERSION}" == @(sdbg|ssmp) ]]; then
      echo "*** A CP2K run using 2 OpenMP threads (default) can be launched with"
      echo "    ${LAUNCH_SCRIPT} cp2k ${CP2K_ROOT}/benchmarks/CI/H2O-32_md.inp"
      echo ""
      echo "*** A CP2K run using only 4 OpenMP threads can be launched with"
      echo "    export OMP_NUM_THREADS=4; ${LAUNCH_SCRIPT} cp2k ${CP2K_ROOT}/benchmarks/CI/H2O-32_md.inp"
    else
      echo "*** An MPI-parallel CP2K run using 2 OpenMP threads for each of the 4 MPI ranks can be launched with"
      echo "    export OMP_NUM_THREADS=2; ${LAUNCH_SCRIPT} mpiexec -n 4 cp2k ${CP2K_ROOT}/benchmarks/CI/H2O-32_md.inp"
    fi
  fi
fi

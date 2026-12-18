#!/usr/bin/env bash
#
# test_cmake_config.sh: Test the installed CMake package config of CP2K (step 4 of make_cp2k.sh)
#
# Usage: test_cmake_config.sh CONFIG_FILE...
#
# The settings are read from the configuration files options.conf, deps.conf,
# and build.conf written by make_cp2k.sh and build_deps.sh.
#
# A minimal CMake project calls find_package(cp2k) for the CP2K installation and
# checks the imported target cp2k::cp2k. This is how CP2K is found by programs
# using CP2K as a library (e.g. GROMACS), which requires that all dependencies
# enabled for the CP2K build are found by the package config as well.

# shellcheck disable=SC2154 # the variables are defined by the configuration files

set -uo pipefail

# shellcheck source=/dev/null
source "$(dirname "$(realpath "${BASH_SOURCE[0]}")")/common.sh"
load_config "$@"
activate_spack_env

TEST_PATH="${CMAKE_BUILD_PATH}"/cmake_config_test
[[ -d "${TEST_PATH}" ]] && rm -rf "${TEST_PATH}"
mkdir -p "${TEST_PATH}"

cat << 'EOF' > "${TEST_PATH}"/CMakeLists.txt
# The policy range enables the policies of newer CMake versions like a program
# using CP2K would do (e.g. CMP0144 for the <PACKAGENAME>_ROOT variables)
cmake_minimum_required(VERSION 3.25...4.3)

project(cp2k_cmake_config_test LANGUAGES C CXX Fortran)

find_package(cp2k CONFIG REQUIRED)

if(NOT TARGET cp2k::cp2k)
  message(FATAL_ERROR "The target cp2k::cp2k is missing after find_package(cp2k)")
endif()

# Check that the CP2K library exists for at least one imported configuration
get_target_property(CP2K_LIBRARY cp2k::cp2k IMPORTED_LOCATION)
if(NOT CP2K_LIBRARY)
  get_target_property(CP2K_CONFIGS cp2k::cp2k IMPORTED_CONFIGURATIONS)
  foreach(CP2K_CONFIG IN LISTS CP2K_CONFIGS)
    get_target_property(CP2K_LIBRARY cp2k::cp2k
                        IMPORTED_LOCATION_${CP2K_CONFIG})
    if(CP2K_LIBRARY)
      break()
    endif()
  endforeach()
endif()
if(NOT CP2K_LIBRARY OR NOT EXISTS "${CP2K_LIBRARY}")
  message(
    FATAL_ERROR "The library of the target cp2k::cp2k was not found: ${CP2K_LIBRARY}")
endif()

message(STATUS "Found CP2K ${cp2k_VERSION} library ${CP2K_LIBRARY}")
EOF

echo -e "\n*** Testing the CMake package config of CP2K ***\n"
set_cmake_werror_flags
# On macOS, CMake would select Apple Clang and possibly flang instead of the GNU compilers
CMAKE_COMPILER_ARGS=()
if [[ "$(uname -s)" == "Darwin" ]]; then
  CMAKE_COMPILER_ARGS=(-DCMAKE_C_COMPILER="$(command -v gcc)"
  -DCMAKE_CXX_COMPILER="$(command -v g++)"
  -DCMAKE_Fortran_COMPILER="$(command -v gfortran)")
fi
# CP2K_ROOT (exported by make_cp2k.sh) points to the CP2K source folder and is
# removed, so that only the CMake package config of the installation is found
if env -u CP2K_ROOT CMAKE_PREFIX_PATH="${INSTALL_PREFIX}${CMAKE_PREFIX_PATH:+:${CMAKE_PREFIX_PATH}}" \
  cmake -S "${TEST_PATH}" -B "${TEST_PATH}"/build "${CMAKE_COMPILER_ARGS[@]}" \
  "${CMAKE_WERROR_FLAGS[@]}" &> "${TEST_PATH}"/cmake.log; then
  grep -- "-- Found CP2K" "${TEST_PATH}"/cmake.log
  echo -e "\nThe CMake package config of CP2K works fine"
else
  [[ "${IN_CONTAINER}" == "yes" ]] && mkdir -p /workspace/artifacts/ && cp "${TEST_PATH}"/cmake.log /workspace/artifacts/cmake_config_test.log
  tail -n 100 "${TEST_PATH}"/cmake.log
  echo -e "\nERROR: The CMake package config of CP2K does not work (see ${TEST_PATH}/cmake.log)"
  echo -e "\nSummary: Testing the CMake package config of CP2K failed"
  echo -e "Status: FAILED\n"
  exit 1
fi

# shellcheck shell=bash
#
# Helper functions and settings shared by make_cp2k.sh and the step scripts in tools/make_cp2k
#
# This file defines functions and exports common environment variables and is sourced by each script.
# The scripts exchange their settings only via configuration files with
# KEY=value lines (values quoted with printf %q) and unset KEY lines for unset
# variables, which are written by write_config and read by load_config:
#
#   options.conf : Resolved settings of make_cp2k.sh (step 1), also printed by --print_config
#   deps.conf    : Settings provided by the CP2K dependency build with build_deps.sh (step 2)
#   build.conf   : Settings provided by the CP2K build with build_cp2k.sh (step 3)

# Disable python bytecode generation to suppress __pycache__ folder creation,
# e.g. in the folder tools/spack with the local Spack package recipes
export PYTHONDONTWRITEBYTECODE=1

# Run a command that downloads data with up to 3 attempts and a backoff
# of 60 s and 120 s to bridge transient network issues
retry_download() {
  local attempt delay=60
  for attempt in 1 2 3; do
    "$@" && return 0
    if ((attempt < 3)); then
      echo "WARNING: Attempt ${attempt} of 3 failed, retrying in ${delay} seconds: $*"
      sleep "${delay}"
      delay=$((delay * 2))
    fi
  done
  return 1
}

# Write the given variables as KEY=value lines to stdout, or as unset KEY lines
# for unset variables, so that loading a configuration reproduces its state
write_config() {
  local name
  for name in "$@"; do
    if [[ -v ${name} ]]; then
      printf '%s=%q\n' "${name}" "${!name}"
    else
      printf 'unset %s\n' "${name}"
    fi
  done
}

# Read and export the variables of the given configuration files in the given order
load_config() {
  local config_file
  if (($# == 0)); then
    echo "ERROR: No configuration file specified"
    echo "Usage: $(basename "${0}") CONFIG_FILE..."
    exit 1
  fi
  for config_file in "$@"; do
    if [[ ! -f "${config_file}" ]]; then
      echo "ERROR: The configuration file ${config_file} was not found"
      exit 1
    fi
    set -a
    # shellcheck source=/dev/null
    source "${config_file}"
    set +a
  done
}

# Print the number of available CPU cores. The CPU affinity (e.g. of a container or a batch job)
# is respected, but not the OpenMP settings, since OMP_NUM_THREADS and OMP_THREAD_LIMIT would
# otherwise limit the result of nproc and thus the number of parallel build processes.
# macOS provides nproc only with GNU coreutils (e.g. from Homebrew).
get_num_cores() {
  if command -v nproc &> /dev/null; then
    env -u OMP_NUM_THREADS -u OMP_THREAD_LIMIT nproc
  else
    sysctl -n hw.ncpu
  fi
}

# Activate the Spack environment with the CP2K dependencies
activate_spack_env() {
  # shellcheck source=/dev/null
  source "${SPACK_ROOT}/share/spack/setup-env.sh"
  if ! spack env list | grep -q "${CP2K_ENV}"; then
    echo "ERROR: No Spack environment \"${CP2K_ENV}\" found"
    exit 1
  fi
  eval "$(spack env activate --sh "${CP2K_ENV}")"
}

# Set the array CMAKE_WERROR_FLAGS to treat CMake developer warnings as errors and
# to suppress the non-target-directive warnings introduced with CMake 4.5, which
# would otherwise fail builds checking for CMake warnings (--fail_on_warnings).
# This warning category is only specified for CMake 4.5 or newer, because CMake 4.4
# rejects unknown warning categories with an error.
set_cmake_werror_flags() {
  local cmake_version
  cmake_version="$(cmake --version | awk 'NR==1 {print $3}')"
  CMAKE_WERROR_FLAGS=(-Werror=dev)
  if [[ "$(printf '%s\n' 4.5 "${cmake_version}" | sort -V | head -n 1)" == "4.5" ]]; then
    CMAKE_WERROR_FLAGS+=(-Wno-non-target-directive)
  fi
  # On macOS (case-insensitive file system), find_dependency(BLAS) and find_dependency(LAPACK)
  # called by dependencies (e.g. PEXSI, greenX) pick up FindBlas.cmake and FindLapack.cmake of
  # CP2K which triggers a CMake author warning about the case mismatch of the module names.
  # This warning has no dedicated category and is thus kept as a warning only
  if [[ "$(uname -s)" == "Darwin" ]]; then
    CMAKE_WERROR_FLAGS+=(-Wno-error=author)
  fi
}

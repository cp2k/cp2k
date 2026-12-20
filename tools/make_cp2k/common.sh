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

# Print the absolute path of the given path. Unlike realpath, this works also on
# macOS if the path does not exist and on Linux if its parent folder does not exist
absolute_path() {
  local path="${1}" missing=""
  [[ "${path}" == /* ]] || path="${PWD}/${path}"
  while [[ ! -d "${path}" ]]; do
    missing="/$(basename "${path}")${missing}"
    path="$(dirname "${path}")"
  done
  path="$(cd "${path}" && pwd -P)"
  path="${path%/}${missing}"
  echo "${path:-/}"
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

# Print the first line of the version output of a command (default option --version) followed
# by the path of the command, or "not found" if the command is not available
tool_info() {
  local cmd="$1" path
  shift
  if path="$(command -v "${cmd}" 2> /dev/null)"; then
    if (($# == 0)); then
      set -- --version
    fi
    echo "$("${cmd}" "$@" 2>&1 | head -n 1) (${path})"
  else
    echo "not found"
  fi
}

# Print information about the operating system, the hardware, and the tools relevant for the
# CP2K build, e.g. to be included in a bug report (see make_cp2k.sh --system_info). All probes
# are fault-tolerant, i.e. a missing command only results in an empty or "not found" entry.
print_system_info() {
  local build_path="${1:-${PWD}}" cpu environment="" gpu="" memory os platform
  # sysctl and other system commands are located in /usr/sbin or /sbin, which may be missing in PATH
  local PATH="${PATH}:/usr/sbin:/sbin"
  if [[ "$(uname -s)" == "Darwin" ]]; then
    os="$(sw_vers -productName 2> /dev/null) $(sw_vers -productVersion 2> /dev/null)"
    os+=" ($(sw_vers -buildVersion 2> /dev/null))"
    cpu="$(sysctl -n machdep.cpu.brand_string 2> /dev/null), $(sysctl -n hw.ncpu) cores"
    if sysctl -n hw.perflevel1.physicalcpu &> /dev/null; then
      cpu+=" ($(sysctl -n hw.perflevel0.physicalcpu) performance"
      cpu+=" + $(sysctl -n hw.perflevel1.physicalcpu) efficiency)"
    fi
    memory="$(sysctl -n hw.memsize 2> /dev/null | awk '{printf "%d GiB", $1 / 1024 ^ 3}')"
    platform="macOS SDK $(xcrun --show-sdk-version 2> /dev/null || echo "not found")"
    platform+=", $(tool_info brew)"
  else
    os="$(
      # shellcheck source=/dev/null
      source /etc/os-release 2> /dev/null && echo "${PRETTY_NAME:-${NAME:-}}"
    )"
    [[ -z "${os}" ]] && os="Linux (unknown distribution)"
    if grep -qi microsoft /proc/version 2> /dev/null; then
      os+=" (WSL)"
    fi
    cpu="$(lscpu 2> /dev/null | awk -F': +' '/^Model name/ {print $2; exit}')"
    [[ -z "${cpu}" ]] && cpu="$(awk -F': +' '/^model name/ {print $2; exit}' /proc/cpuinfo 2> /dev/null)"
    cpu+=", $(lscpu -p=Core,Socket 2> /dev/null | grep -v '#' | sort -u | wc -l) physical cores"
    memory="$(awk '/^MemTotal/ {t = $2} /^MemAvailable/ {a = $2}
      END {printf "%.1f GiB (%.1f GiB available)", t / 1024 ^ 2, a / 1024 ^ 2}' /proc/meminfo 2> /dev/null)"
    platform="$(ldd --version 2>&1 | head -n 1)"
  fi
  if [[ -f /.dockerenv || -f /run/.containerenv ]]; then
    environment+="container, "
  fi
  if [[ -f /etc/cray-release || -n "${CRAYPE_VERSION:-}" ]]; then
    environment+="Cray PE ${CRAYPE_VERSION:-}, "
  fi
  if [[ -n "${SLURM_JOB_ID:-}" ]]; then
    environment+="Slurm job ${SLURM_JOB_ID}, "
  elif [[ -n "${PBS_JOBID:-}" ]]; then
    environment+="PBS job ${PBS_JOBID}, "
  fi
  environment="${environment%, }"
  if command -v nvidia-smi &> /dev/null; then
    gpu="$(nvidia-smi --query-gpu=name,driver_version --format=csv,noheader 2> /dev/null |
      sort | uniq -c | awk '{n = $1; $1 = ""; printf "%s%d x%s", (NR > 1 ? ", " : ""), n, $0}')"
  fi
  echo ""
  echo "System information"
  echo "  OS            = ${os}, kernel $(uname -r), $(uname -m)"
  echo "  Platform      = ${platform}"
  echo "  Environment   = ${environment:-native}"
  echo "  CPU           = ${cpu}, $(get_num_cores) usable"
  echo "  Memory        = ${memory}"
  [[ -n "${gpu}" ]] && echo "  GPU           = ${gpu}"
  echo "  bash          = ${BASH_VERSION} (${BASH})"
  echo "  Python        = $(tool_info python3 -V)"
  echo "  gcc           = $(tool_info gcc)"
  echo "  g++           = $(tool_info g++)"
  echo "  gfortran      = $(tool_info gfortran)"
  if command -v nvcc &> /dev/null; then
    echo "  nvcc          = $(nvcc --version 2> /dev/null | tail -n 1) ($(command -v nvcc))"
  fi
  echo "  CMake         = $(tool_info cmake)"
  if [[ "$(uname -s)" == "Darwin" ]]; then
    echo "  Make          = $(tool_info gmake)"
  else
    echo "  Make          = $(tool_info make)"
  fi
  echo "  Git           = $(tool_info git)"
  # File systems of the build path, the home folder, the temporary folder (e.g. used by Spack),
  # and the shared memory (needed for the MPI communication), each file system printed only once
  local disk_paths=("${build_path}" "${HOME:-/}" "${TMPDIR:-/tmp}")
  if [[ -d /dev/shm ]]; then
    disk_paths+=(/dev/shm)
  fi
  echo "  Disk space    = $(printf '%s, ' "${disk_paths[@]}" | sed 's/, $//')"
  df -Ph "${disk_paths[@]}" 2> /dev/null | awk '!seen[$0]++ {print "    " $0}'
  echo ""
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

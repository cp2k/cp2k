#!/usr/bin/env bash
#
# test_performance.sh: Run the CP2K benchmarks (step 4 of make_cp2k.sh)
#
# Usage: test_performance.sh CONFIG_FILE...
#
# The settings are read from the configuration files options.conf, deps.conf,
# and build.conf written by make_cp2k.sh, build_deps.sh, and build_cp2k.sh.
# The script run_benchmarks is created by build_cp2k.sh for psmp builds.

# shellcheck disable=SC2154 # the variables are defined by the configuration files

set -uo pipefail

# shellcheck source=/dev/null
source "$(dirname "$(realpath "${BASH_SOURCE[0]}")")/common.sh"
load_config "$@"
activate_spack_env

# Optionally, run CP2K benchmark as performance check
if [[ "${VERSION}" == "psmp" ]]; then
  if [[ "${RUN_BENCHMARK}" == "yes" ]]; then
    echo -e "\n*** Launching benchmark run using the script ${INSTALL_PREFIX}/bin/run_benchmarks\n"
    ${LAUNCH_SCRIPT} run_benchmarks "${BENCHMARK_PROFILE:-openmp}"
    EXIT_CODE=$?
    if ((EXIT_CODE != 0)); then
      echo "ERROR: The benchmark run failed with the error code ${EXIT_CODE}"
      exit "${EXIT_CODE}"
    fi
  else
    if [[ "${IN_CONTAINER}" != "yes" ]]; then
      echo ""
      echo "*** A benchmark run can be launched with"
      echo "    ${LAUNCH_SCRIPT} run_benchmarks"
      echo ""
    fi
  fi
fi

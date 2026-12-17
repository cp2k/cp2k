#!/usr/bin/env bash
#
# test_gromacs.sh: Run the GROMACS/CP2K QM/MM unit test
#
# Usage: test_gromacs.sh [LAUNCH_SCRIPT]
#
# The test runs the GROMACS binary and the unit test qmmm_applied_forces-test,
# both installed by build_gromacs.sh, with the given launch script (default:
# /opt/cp2k/install/bin/launch). Unlike the step scripts of make_cp2k.sh, this
# script does not need any configuration file or Spack environment and can thus
# also be run in a container image with only the CP2K installation.
#
# The result is reported by the "Summary:" and "Status:" lines. The exit code is
# zero also for a failed test, since a failure usually originates from GROMACS.

set -uo pipefail

LAUNCH_SCRIPT="${1:-/opt/cp2k/install/bin/launch}"

if [[ ! -x "${LAUNCH_SCRIPT}" ]]; then
  echo "ERROR: The launch script ${LAUNCH_SCRIPT} was not found"
  exit 1
fi

# Suppress GROMACS quote and reminder messages
export GMX_NO_QUOTES=1

# The GROMACS binary is called gmx_mpi for an MPI build
GROMACS_BINARY="gmx"
if "${LAUNCH_SCRIPT}" bash -c "command -v gmx_mpi" &> /dev/null; then
  GROMACS_BINARY="gmx_mpi"
fi

# Retrieve the GROMACS revision from the version information
if GROMACS_INFO="$("${LAUNCH_SCRIPT}" "${GROMACS_BINARY}" --version 2>&1)"; then
  echo "${GROMACS_INFO}"
  GROMACS_REVISION="$(sed -n -E 's/^GIT SHA1 hash: *([0-9a-f]{7}).*/\1/p' <<< "${GROMACS_INFO}")"
  GROMACS_REVISION="${GROMACS_REVISION:-unknown}"
else
  echo "${GROMACS_INFO}"
  echo -e "\nSummary: The GROMACS binary ${GROMACS_BINARY} could not be run"
  echo -e "Status: FAILED\n"
  exit 0
fi

echo -e "\n*** Running GROMACS/CP2K QM/MM unit test ***\n"
# Run the test in a temporary folder, since it writes files to the working directory
WORK_DIR="$(mktemp -d)"
trap 'rm -rf "${WORK_DIR}"' EXIT
if (cd "${WORK_DIR}" && "${LAUNCH_SCRIPT}" qmmm_applied_forces-test); then
  echo -e "\nSummary: GROMACS commit ${GROMACS_REVISION} works fine"
  echo -e "Status: OK\n"
else
  echo -e "\nSummary: Something is wrong with GROMACS commit ${GROMACS_REVISION}"
  echo -e "Status: FAILED\n"
fi

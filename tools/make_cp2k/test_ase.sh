#!/usr/bin/env bash
#
# test_ase.sh: Run the ASE tests for the CP2K calculator
#
# Usage: test_ase.sh [LAUNCH_SCRIPT]
#
# The test runs the ASE tests for the CP2K calculator with the ASE installation
# created by build_ase.sh in the folder ase of the CP2K installation, which is
# found relative to the given launch script (default: /opt/cp2k/install/bin/launch).
# Unlike the step scripts of make_cp2k.sh, this script does not need any
# configuration file or Spack environment and can thus also be run in a
# container image with only the CP2K installation.
#
# If the environment variable PYTEST_DEBUG_TEMPROOT is set, the files of the
# test runs are kept in that folder, e.g. for an upload as CI artifacts.
#
# The result is reported by the "Summary:" and "Status:" lines. The exit code is
# zero also for a failed test, since a failure usually originates from ASE.

set -uo pipefail

LAUNCH_SCRIPT="${1:-/opt/cp2k/install/bin/launch}"

if [[ ! -x "${LAUNCH_SCRIPT}" ]]; then
  echo "ERROR: The launch script ${LAUNCH_SCRIPT} was not found"
  exit 1
fi

ASE_PATH="$(dirname "$(dirname "$(realpath "${LAUNCH_SCRIPT}")")")"/ase
if [[ ! -x "${ASE_PATH}"/bin/ase ]]; then
  echo "ERROR: No ASE installation found in ${ASE_PATH}"
  exit 1
fi

# The ASE revision is written by build_ase.sh, since the ASE source folder is not kept
ASE_REVISION="$(cat "${ASE_PATH}"/REVISION 2> /dev/null)"
ASE_REVISION="${ASE_REVISION:-unknown}"

if [[ -n "${PYTEST_DEBUG_TEMPROOT:-}" ]]; then
  mkdir -p "${PYTEST_DEBUG_TEMPROOT}"
  export PYTEST_DEBUG_TEMPROOT
fi

# The ASE tests are run in the folder of the installed ASE test suite
echo -e "\n*** Running ASE tests ***\n"
if "${LAUNCH_SCRIPT}" ase test -j 0 -c cp2k calculator/cp2k; then
  echo -e "\nSummary: ASE commit ${ASE_REVISION} works fine"
  echo -e "Status: OK\n"
else
  echo -e "\nSummary: Something is wrong with ASE commit ${ASE_REVISION}"
  echo -e "Status: FAILED\n"
fi

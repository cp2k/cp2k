#!/bin/bash -e

# author: Ole Schuett

echo -e "\n========== Installing Dependencies =========="
apt-get -o Acquire::Retries=3 update -qq
export DEBIAN_FRONTEND=noninteractive
export DEBCONF_NONINTERACTIVE_SEEN=true
apt-get -o Acquire::Retries=3 install -qq --no-install-recommends \
  git \
  python3 \
  python3-venv \
  python3-pip \
  python3-wheel \
  python3-setuptools
rm -rf /var/lib/apt/lists/*

# Create and activate a virtual environment for Python packages.
python3 -m venv /opt/venv
export PATH="/opt/venv/bin:$PATH"

echo -e "\n========== Installing Phonopy =========="
git clone --quiet --depth=1 --single-branch -b main https://github.com/phonopy/phonopy.git /opt/phonopy
cd /opt/phonopy/
pip3 install ".[cp2k]"

# Workaround https://github.com/hgrecco/pint/issues/1974
# See also https://github.com/cp2k/cp2k-input-tools/issues/110
pip3 install Pint==0.24.4

# The launch script of the CP2K installation sets up the environment for the CP2K binary
CP2K=(/opt/cp2k/install/bin/launch cp2k.psmp)
if ! "${CP2K[@]}" --version; then
  echo -e "\nERROR: The CP2K binary cannot be launched"
  echo -e "\nSummary: The CP2K binary cannot be launched.\nStatus: FAILED\n"
  exit 0
fi

echo -e "\n========== Running Phonopy Test =========="
mkdir tmp
cd tmp
cp ../example/Si-CP2K/Si.inp .

set +e # disable error trapping for remainder of script
(
  set -e # abort on error
  # Following example/Si-CP2K/README.md
  phonopy-init --cp2k -c Si.inp -d --dim="2 2 2"
  OMP_NUM_THREADS=2 "${CP2K[@]}" Si-supercell-001.inp &> cp2k.out
  phonopy-init --cp2k -f Si-supercell-001-forces-1_0.xyz
)
EXIT_CODE=$?

PHONOPY_REVISION=$(git rev-parse --short HEAD)
if ((EXIT_CODE)); then
  echo -e "\nSummary: Something is wrong with Phonopy commit ${PHONOPY_REVISION}."
  echo -e "Status: FAILED\n"
else
  echo -e "\nSummary: Phonopy commit ${PHONOPY_REVISION} works fine."
  echo -e "Status: OK\n"
fi

#EOF

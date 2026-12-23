#!/bin/bash -e

# author: Thomas D. Kühne

set -x

# Report a failure of the setup steps below, which abort the script due to "bash -e"
trap 'echo -e "\nSummary: Setup of the Python interface tests failed.\nStatus: FAILED\n"' ERR

echo -e "\n========== Installing Python Test Dependencies =========="
apt-get -o Acquire::Retries=3 update -qq
export DEBIAN_FRONTEND=noninteractive
export DEBCONF_NONINTERACTIVE_SEEN=true
apt-get -o Acquire::Retries=3 install -qq --no-install-recommends \
  ca-certificates \
  cmake \
  git \
  make \
  pkg-config \
  python3 \
  python3-dev \
  python3-pip \
  python3-venv \
  wget
rm -rf /var/lib/apt/lists/*

python3 -m venv /opt/python-interface-venv
export PATH="/opt/python-interface-venv/bin:$PATH"
pip3 install -r /opt/cp2k/python/requirements-aiida.txt
cd /opt/cp2k
pip3 install './python[test,openmm,typing]'
pip3 check
python3 -c 'import aiida, aiida_cp2k, aiida_common_workflows'
export CP2K_TEST_AIIDA=1

# Keep the serial build, using the pinned upstream tarball instead of GitHub.
wget --quiet --tries=3 --timeout=30 -O /opt/lammps.tar.gz \
  https://www.cp2k.org/static/downloads/lammps-30Sep2026.tar.gz
echo "a3daf373ff07b8dd98773f2eed2707d0bc5dac96ee2a2599b0d2d98d91c9d20a  /opt/lammps.tar.gz" | sha256sum --check
mkdir -p /opt/lammps
tar -xzf /opt/lammps.tar.gz -C /opt/lammps --strip-components=1
rm /opt/lammps.tar.gz
cmake -S /opt/lammps/cmake -B /opt/lammps/build \
  -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=ON -DBUILD_MPI=OFF \
  -DPKG_MISC=ON -DBUILD_OMP=OFF
cmake --build /opt/lammps/build --target lammps -j "$(nproc)"
export PYTHONPATH="/opt/lammps/python${PYTHONPATH:+:${PYTHONPATH}}"
export LD_LIBRARY_PATH="/opt/lammps/build${LD_LIBRARY_PATH:+:${LD_LIBRARY_PATH}}"
export CP2K_TEST_LAMMPS=1

echo -e "\n========== Direct Python Interface Tests =========="
export CP2K_TEST_LIBRARY=/opt/cp2k/install/lib/libcp2k.so
export CP2K_TEST_EXECUTABLE=/opt/cp2k/install/bin/cp2k.ssmp
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
test -s "${CP2K_TEST_LIBRARY}"
test -x "${CP2K_TEST_EXECUTABLE}"
mkdir -p /workspace/artifacts

if python3 -m mypy --strict --config-file python/pyproject.toml &&
  timeout 15m /opt/cp2k/install/bin/launch python3 -m pytest python/tests -q -ra \
    --basetemp=/workspace/artifacts/python-tests; then
  echo -e "\nSummary: Direct Python interface type checks and tests passed."
  echo -e "Status: OK\n"
else
  echo -e "\nSummary: Direct Python interface type checks or tests failed."
  echo -e "Status: FAILED\n"
fi

#EOF

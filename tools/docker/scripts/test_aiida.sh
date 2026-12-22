#!/bin/bash -e

# author: Ole Schuett

echo -e "\n========== Installing Dependencies =========="
apt-get -o Acquire::Retries=3 update -qq
export DEBIAN_FRONTEND=noninteractive
export DEBCONF_NONINTERACTIVE_SEEN=true
apt-get -o Acquire::Retries=3 install -qq --no-install-recommends \
  python3-setuptools \
  python3-wheel \
  python3-pip \
  python3-venv \
  python3-dev \
  postgresql \
  libpq-dev \
  rabbitmq-server \
  locales \
  plocate \
  sudo \
  git \
  ssh
rm -rf /var/lib/apt/lists/*

# Create and activate a virtual environment for Python packages.
python3 -m venv /opt/venv
export PATH="/opt/venv/bin:$PATH"

# Some buggy Python packages open utf8 files in text mode.
# As a workaround we set locale.getpreferredencoding() to utf8.
export LANG="en_US.UTF-8" LANGUAGE="en_US:en" LC_ALL="en_US.UTF-8"
locale-gen ${LANG}

# Pick a compiler (needed to build some Python packages)
export CC=gcc

echo -e "\n========== Installing AiiDA-CP2K plugin =========="
git clone --quiet https://github.com/aiidateam/aiida-cp2k.git /opt/aiida-cp2k/
cd /opt/aiida-cp2k/
# CP2K always enables extended FFT lengths now. Keep the band-structure test,
# but drop its removed input keyword until aiidateam/aiida-cp2k#233 is merged.
sed -i '/"EXTENDED_FFT_LENGTHS": True,/d' examples/single_calculations/example_bands.py
# The band-structure test requires the energy levels at the GAMMA point within 1e-7 eV,
# although the SCF is converged only with EPS_SCF 1e-4. Allow deviations of up to 1e-5 eV.
sed -i 's/ - expected_gamma_kpoint)) < 1e-7:/ - expected_gamma_kpoint)) < 1e-5:/' \
  examples/single_calculations/example_bands.py
# For compatibility of Python 3.14
# pip3 install './[dev]'
pip3 install .
pip3 install 'pytest>=8.4' 'pgtest~=1.3'

echo -e "\n========== Configuring AiiDA =========="
AS_UBUNTU_USER="sudo -u ubuntu -H"

# start RabbitMQ
service rabbitmq-server start

# start and configure PostgreSQL
service postgresql start

# create aiida profile
$AS_UBUNTU_USER /opt/venv/bin/verdi presto

# fake the presents of conda
ln -s /bin/true /usr/bin/conda

# fake the presents of aiida-pseudo
ln -s /bin/true /usr/bin/aiida-pseudo

# setup code
mkdir -p /opt/conda/envs/cp2k/bin/
# The AiiDA tests run as user ubuntu, thus the launch script of the CP2K installation, which
# sets up the environment for the CP2K binary, has to be executable for all users
chmod 755 /opt/cp2k/install/bin/launch
cat > /opt/conda/envs/cp2k/bin/cp2k.psmp << EndOfMessage
#!/bin/bash -e
export OMP_NUM_THREADS=2
exec /opt/cp2k/install/bin/launch cp2k.psmp "\$@"
EndOfMessage
chmod +x /opt/conda/envs/cp2k/bin/cp2k.psmp

# The AiiDA localhost computer runs "mpirun", which is provided by the Spack environment
MPIRUN="$(/opt/cp2k/install/bin/launch bash -c 'command -v mpirun')"
cat > /usr/local/bin/mpirun << EndOfMessage
#!/bin/bash -e
exec /opt/cp2k/install/bin/launch ${MPIRUN} "\$@"
EndOfMessage
chmod +x /usr/local/bin/mpirun

# Check that user ubuntu can run CP2K, since a failing CP2K run does not show up in the report
echo -e "\n========== Checking CP2K =========="
if ! $AS_UBUNTU_USER mpirun -np 1 /opt/conda/envs/cp2k/bin/cp2k.psmp --version; then
  echo -e "\nSummary: CP2K cannot be run by user ubuntu."
  echo -e "Status: FAILED\n"
  exit 0
fi

echo -e "\n========== Running AiiDA-CP2K Tests =========="
set +e # disable error trapping for remainder of script
(
  set -e         # abort on error
  ulimit -t 1800 # abort after 30 minutes
  # The MD restart test relies on CP2K exceeding a walltime of 14 seconds within 8 MD steps,
  # which is not the case on faster machines, thus it is skipped
  $AS_UBUNTU_USER /opt/venv/bin/py.test -k "not example_sirius and not example_base_md_restart"
)

EXIT_CODE=$?

# Show the end of the CP2K output and the error output of each incomplete CP2K run
if ((EXIT_CODE)); then
  echo -e "\n========== Incomplete CP2K Runs =========="
  find /tmp -name aiida.out -print0 2> /dev/null | while IFS= read -r -d '' output_file; do
    if ! grep -q "PROGRAM STOPPED IN" "${output_file}"; then
      echo -e "\n---------- ${output_file} ----------"
      tail -n 20 "${output_file}"
      stderr_file="$(dirname "${output_file}")/_scheduler-stderr.txt"
      [[ -s "${stderr_file}" ]] && tail -n 20 "${stderr_file}"
    fi
  done
fi

AIIDA_COMMIT=$(git rev-parse --short HEAD)

if ((EXIT_CODE)); then
  echo -e "\nSummary: Something is wrong with aiida-cp2k commit ${AIIDA_COMMIT}."
  echo -e "Status: FAILED\n"
else
  echo -e "\nSummary: aiida-cp2k commit ${AIIDA_COMMIT} works fine."
  echo -e "Status: OK\n"
fi

#EOF

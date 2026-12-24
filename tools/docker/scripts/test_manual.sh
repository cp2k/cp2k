#!/bin/bash -e

# author: Ole Schuett

# Report a failure of the setup steps below, which abort the script due to "bash -e"
trap 'echo -e "\nSummary: Setup of the manual generation failed.\nStatus: FAILED\n"' ERR

echo -e "\n========== Installing Dependencies =========="
apt-get -o Acquire::Retries=3 update -qq
export DEBIAN_FRONTEND=noninteractive
export DEBCONF_NONINTERACTIVE_SEEN=true
apt-get -o Acquire::Retries=3 install -qq --no-install-recommends \
  default-jre-headless \
  libsaxonhe-java \
  python3 \
  python3-pip \
  python3-venv
rm -rf /var/lib/apt/lists/*

# Create and activate a virtual environment for Python packages.
python3 -m venv /opt/venv
export PATH="/opt/venv/bin:$PATH"

# install python packages
pip3 install -r /opt/cp2k/docs/requirements.txt

echo -e "\n========== Generating Manual =========="

mkdir -p /workspace/artifacts/manual
cd /workspace/artifacts/manual

# The launch script of the CP2K installation sets up the environment for the CP2K binary
/opt/cp2k/install/bin/launch cp2k.pdbg --version
/opt/cp2k/install/bin/launch cp2k.pdbg --xml

set +e # disable error trapping for remainder of script
trap - ERR
(
  set -e # abort if error is encountered
  /opt/cp2k/docs/generate_input_reference.py ./cp2k_input.xml
  echo ""
  sphinx-build /opt/cp2k/docs/ /workspace/artifacts/manual -W -n --keep-going --jobs 32
  /opt/cp2k/docs/fix_github_links.py /workspace/artifacts/manual
  (
    cd /opt/cp2k/docs
    python3 -m pagefind --site /workspace/artifacts/manual
  )
  rm -rf /workspace/artifacts/manual/.doctrees
)
EXIT_CODE=$?
if ((EXIT_CODE)); then
  echo -e "\nSummary: Sphinx build failed"
  echo -e "Status: FAILED\n"
  exit
fi

echo -e "\n========== Generating VIM Plugin =========="
(
  set -e                            # abort if error is encountered
  sed -i 's/\x0/?/g' cp2k_input.xml # replace null bytes which would crash saxon
  SAXON="java -jar /usr/share/java/Saxon-HE.jar"
  $SAXON -o:cp2k.vim ./cp2k_input.xml /opt/cp2k/tools/input_editing/vim/vim.xsl
)
EXIT_CODE=$?
if ((EXIT_CODE)); then
  echo -e "\nSummary: Saxon run failed."
  echo -e "Status: FAILED\n"
  exit
fi

echo -e "\nSummary: Manual generation works fine."
echo -e "Status: OK\n"

#EOF

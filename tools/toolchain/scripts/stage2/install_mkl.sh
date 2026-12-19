#!/bin/bash -e

# TODO: Review and if possible fix shellcheck errors.
# shellcheck disable=all

[ "${BASH_SOURCE[0]}" ] && SCRIPT_NAME="${BASH_SOURCE[0]}" || SCRIPT_NAME=$0
SCRIPT_DIR="$(cd "$(dirname "$SCRIPT_NAME")/.." && pwd -P)"

source "${SCRIPT_DIR}"/common_vars.sh
source "${SCRIPT_DIR}"/tool_kit.sh
source "${SCRIPT_DIR}"/signal_trap.sh
source "${INSTALLDIR}"/toolchain.conf
source "${INSTALLDIR}"/toolchain.env

[ -f "${BUILDDIR}/setup_mkl" ] && rm "${BUILDDIR}/setup_mkl"

MKL_FFTW="${MKL_FFTW}"
MKL_SCALAPACK="${MKL_SCALAPACK}"

! [ -d "${BUILDDIR}" ] && mkdir -p "${BUILDDIR}"
cd "${BUILDDIR}"

case "${with_mkl}" in
  __INSTALL__)
    echo "==================== Installing MKL ===================="
    report_error ${LINENO} "Installation of Intel MKL is not supported; please install manually."
    exit 1
    ;;
  __SYSTEM__)
    echo "==================== Finding MKL from system paths ===================="
    if ! [ -z "${MKLROOT}" ]; then
      echo "MKLROOT is found to be ${MKLROOT}"
    else
      report_error ${LINENO} "Cannot find env variable MKLROOT, the script relies on it being set. Please check in MKL installation and use --with-mkl=<location> to pass the path to MKL root directory to this script."
      exit 1
    fi
    check_lib -lm
    check_lib -ldl
    ;;
  __DONTUSE__)
    # Nothing to do
    ;;
  *)
    echo "==================== Linking MKL to user paths ===================="
    check_dir "${with_mkl}"
    MKLROOT="${with_mkl}"
    ;;
esac
if [ "${with_mkl}" != "__DONTUSE__" ]; then
  case ${SYSTEM_ARCH} in
    x86_64)
      mkl_arch_dir="intel64"
      MKL_CFLAGS="-m64"
      ;;
    i386)
      mkl_arch_dir="ia32"
      MKL_CFLAGS="-m32"
      ;;
    *)
      report_error $LINENO "MKL only supports intel64 (x86_64) and ia32 (i386) at the moment, and your system architecture is $SYSTEM_ARCH"
      exit 1
      ;;
  esac
  mkl_lib_dir="${MKLROOT}/lib/${mkl_arch_dir}"
  # check we have required libraries
  case "${mkl_interface}" in
    gnu) mkl_interface_lib="mkl_gf_lp64" ;;
    intel) mkl_interface_lib="mkl_intel_lp64" ;;
  esac
  # Consumers such as PLUMED also link MKL without the compiler's OpenMP flag.
  mkl_runtime=""
  case "${mkl_thread}" in
    sequential) mkl_thread_lib="mkl_sequential" ;;
    gnu)
      mkl_thread_lib="mkl_gnu_thread"
      mkl_runtime=" -lgomp"
      ;;
    intel)
      mkl_thread_lib="mkl_intel_thread"
      mkl_runtime=" -liomp5"
      ;;
  esac
  echo "Using ${mkl_interface_lib} interface and ${mkl_thread_lib} threading"
  mkl_required_libs="lib${mkl_interface_lib}.so lib${mkl_thread_lib}.so libmkl_core.so"
  for ii in $mkl_required_libs; do
    if [ ! -f "$mkl_lib_dir/${ii}" ]; then
      report_error $LINENO "missing MKL library ${ii}"
      exit 1
    fi
  done

  if [ "${MKL_SCALAPACK}" = "yes" ]; then
    mkl_scalapack_lib="-lmkl_scalapack_lp64"
    case ${MPI_MODE} in
      intelmpi | mpich)
        mkl_blacs_lib="-lmkl_blacs_intelmpi_lp64"
        ;;
      openmpi)
        mkl_blacs_lib="-lmkl_blacs_openmpi_lp64"
        ;;
    esac
  else
    echo "Not using MKL provided ScaLAPACK and BLACS"
    mkl_scalapack_lib=""
    mkl_blacs_lib=""
  fi

  # set the correct lib flags from MKL link adviser
  MKL_LIBS="-L${mkl_lib_dir} -Wl,-rpath,${mkl_lib_dir} ${mkl_scalapack_lib}"
  MKL_LIBS+=" -Wl,--start-group -l${mkl_interface_lib} -l${mkl_thread_lib} -lmkl_core"
  MKL_LIBS+=" ${mkl_blacs_lib} -Wl,--end-group${mkl_runtime} -lpthread -lm -ldl"
  # setup_mkl disables using separate FFTW library (see below)
  MKL_CFLAGS="${MKL_CFLAGS} -I${MKLROOT}/include"
  if [ "${MKL_FFTW}" != "no" ]; then
    MKL_CFLAGS+=" -I${MKLROOT}/include/fftw"
  fi

  # write setup files
  cat << EOF > "${BUILDDIR}/setup_mkl"
export MKLROOT="${MKLROOT}"
export MKL_CFLAGS="${MKL_CFLAGS}"
export MKL_LIBS="${MKL_LIBS}"
export MATH_CFLAGS="\${MATH_CFLAGS} ${MKL_CFLAGS}"
export MATH_LIBS="\${MATH_LIBS} ${MKL_LIBS}"
EOF
  if [ "${MKL_FFTW}" = "yes" ]; then
    cat << EOF >> "${BUILDDIR}/setup_mkl"
export FFTW3_INCLUDES="-I${MKLROOT}/include/fftw"
export FFTW3_LIBS="${MKL_LIBS}"
export FFTW_LIBS="${MKL_LIBS}"
EOF
  fi
  filter_setup "${BUILDDIR}/setup_mkl" "${SETUPFILE}"
fi

load "${BUILDDIR}/setup_mkl"
write_toolchain_env "${INSTALLDIR}"

cd "${ROOTDIR}"
report_timing "mkl"

#!/usr/bin/env python3

# author: Ole Schuett

import argparse
import io
import sys
from pathlib import Path
from typing import Any

# Avoid uutils tee crashes on pipes (#6622). Remove once all Ubuntu 26.x images
# ship uutils coreutils 0.13.0 or later (uutils/coreutils#15238).
GNU_TEE = "RUN test -x /usr/bin/gnutee && ln -s /usr/bin/gnutee /usr/local/bin/tee\n"


# ======================================================================================
def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()

    for version in "sdbg", "ssmp", "pdbg", "psmp":
        with OutputFile(f"Dockerfile.test_{version}", args.check) as f:
            mpi_mode = "mpich" if version.startswith("p") else "no"
            f.write(install_deps_toolchain(mpi_mode=mpi_mode))
            f.write(regtest("toolchain", version))

    with OutputFile(f"Dockerfile.test_generic_psmp", args.check) as f:
        f.write(install_deps_toolchain(target_cpu="generic"))
        f.write(regtest("toolchain_generic", "psmp"))

    with OutputFile(f"Dockerfile.test_openmpi-psmp", args.check) as f:
        f.write(install_deps_toolchain(mpi_mode="openmpi"))
        f.write(regtest("toolchain", "psmp"))

    with OutputFile(f"Dockerfile.test_fedora-psmp", args.check) as f:
        f.write(install_deps_toolchain(base_image="fedora:44"))
        f.write(regtest("toolchain", "psmp"))

    with OutputFile(f"Dockerfile.test_rawhide-pdbg", args.check) as f:
        f.write(install_deps_toolchain(base_image="fedora:rawhide"))
        f.write(regtest("toolchain", "pdbg"))

    for version in "ssmp", "psmp":
        mpi_mode = "intelmpi" if version.startswith("p") else "no"
        f.write(install_deps_toolchain(mpi_mode=mpi_mode))
        with OutputFile(f"Dockerfile.test_intel-ifort-{version}", args.check) as f:
            base_image = "intel/hpckit:2024.2.1-0-devel-ubuntu22.04"
            f.write(install_deps_toolchain_intel(base_image, mpi_mode, with_ifx="no"))
            f.write(regtest("toolchain_intel", version))
        with OutputFile(f"Dockerfile.test_intel-ifx-{version}", args.check) as f:
            base_image = "intel/oneapi-hpckit:2025.2.2-0-devel-ubuntu24.04"
            f.write(install_deps_toolchain_intel(base_image, mpi_mode, with_ifx="yes"))
            f.write(regtest("toolchain_intel", version))

    for version in "ssmp", "psmp":
        mpi_mode = "mpich" if version.startswith("p") else "no"
        with OutputFile(f"Dockerfile.test_gcc-mkl-{version}", args.check) as f:
            f.write(install_deps_toolchain_mkl(mpi_mode=mpi_mode))
            f.write(regtest("toolchain_mkl", version))

    # Spack/CMake based testers

    testopts = f"--keepalive"

    with OutputFile(f"Dockerfile.test_spack_pdbg", args.check) as f:
        f.write(
            install_cp2k_spack(
                version="pdbg",
                mpi_mode="mpich",
                feature_flags="",
                testopts="",
                image_tag=f.image_tag,
            )
        )

    for gcc_version in 10, 11, 12, 13, 14, 15, 16:
        with OutputFile(
            f"Dockerfile.test_spack_psmp-gcc{gcc_version}", args.check
        ) as f:
            if gcc_version > 15:
                base_image = "ubuntu:26.10"
            elif gcc_version > 12:
                base_image = "ubuntu:26.04"
            else:
                base_image = "ubuntu:24.04"
            feature_flags = "" if gcc_version > 10 else "-df libtorch"
            f.write(
                install_cp2k_spack(
                    version="psmp",
                    mpi_mode="mpich",
                    gcc_version=gcc_version,
                    base_image=base_image,
                    feature_flags=feature_flags,
                    testopts=testopts,
                    image_tag=f.image_tag,
                )
            )

    with OutputFile(f"Dockerfile.test_spack_pdbg-rawhide", args.check) as f:
        f.write(
            install_cp2k_spack(
                version="pdbg",
                mpi_mode="mpich",
                base_image="fedora:rawhide",
                feature_flags="",
                testopts=testopts,
                image_tag=f.image_tag,
            )
        )

    with OutputFile(f"Dockerfile.test_spack_psmp-fedora", args.check) as f:
        f.write(
            install_cp2k_spack(
                version="psmp",
                mpi_mode="mpich",
                base_image="fedora:latest",
                feature_flags="",
                testopts=testopts,
                image_tag=f.image_tag,
            )
        )

    with OutputFile(f"Dockerfile.test_spack_psmp-opensuse", args.check) as f:
        f.write(
            install_cp2k_spack(
                version="psmp",
                mpi_mode="mpich",
                base_image="opensuse/leap:16.0",
                gcc_version=13,
                feature_flags="",
                testopts=testopts,
                image_tag=f.image_tag,
            )
        )

    with OutputFile(f"Dockerfile.test_spack_psmp-rockylinux", args.check) as f:
        f.write(
            install_cp2k_spack(
                version="psmp",
                mpi_mode="mpich",
                base_image="rockylinux/rockylinux:10",
                gcc_version=14,
                feature_flags="",
                testopts=testopts,
                image_tag=f.image_tag,
            )
        )

    with OutputFile(f"Dockerfile.test_spack_psmp-arm64", args.check) as f:
        f.write(
            install_cp2k_spack(
                version="psmp",
                mpi_mode="mpich",
                base_image="arm64v8/ubuntu:26.04",
                # Same feature selection as the toolchain based ARM64 tester
                feature_flags="-df ace -df deepmd -df dlaf -df gauxc -df libtorch -df openpmd -df pexsi",
                testopts=testopts,
                image_tag=f.image_tag,
            )
        )

    with OutputFile(f"Dockerfile.test_spack_psmp-4x2", args.check) as f:
        f.write(
            install_cp2k_spack(
                version="psmp",
                mpi_mode="mpich",
                feature_flags="",
                testopts=f"--keepalive --mpiranks=4 --ompthreads=2",
                image_tag=f.image_tag,
            )
        )

    with OutputFile(f"Dockerfile.test_spack_openmpi-pdbg", args.check) as f:
        f.write(
            install_cp2k_spack(
                version="pdbg",
                mpi_mode="openmpi",
                feature_flags="",
                testopts="--timeout 400",
                image_tag=f.image_tag,
            )
        )

    with OutputFile(f"Dockerfile.test_spack_openmpi-psmp", args.check) as f:
        f.write(
            install_cp2k_spack(
                version="psmp",
                mpi_mode="openmpi",
                feature_flags="",
                testopts=testopts,
                image_tag=f.image_tag,
            )
        )

    with OutputFile(f"Dockerfile.test_spack_sdbg", args.check) as f:
        f.write(install_cp2k_spack(version="sdbg", mpi_mode="no", testopts=""))

    with OutputFile(f"Dockerfile.test_spack_minimal", args.check) as f:
        f.write(
            install_cp2k_spack(
                version="sdbg",
                mpi_mode="no",
                feature_flags="-df all",
                build_flags=" -fow",
                testopts="",
            )
        )

    with OutputFile(f"Dockerfile.test_spack_ssmp", args.check) as f:
        f.write(
            install_cp2k_spack(
                version="ssmp",
                mpi_mode="no",
                testopts=testopts,
                image_tag=f.image_tag,
            )
        )

    with OutputFile(f"Dockerfile.test_spack_ssmp-static", args.check) as f:
        f.write(
            install_cp2k_spack(
                version="ssmp-static",
                mpi_mode="no",
                testopts=testopts,
                image_tag=f.image_tag,
            )
        )

    with OutputFile(f"Dockerfile.test_spack_sdbg-A40", args.check) as f:
        f.write(
            install_cp2k_spack(
                version="sdbg",
                mpi_mode="no",
                base_image="nvidia/cuda:12.9.1-devel-ubuntu24.04",
                gcc_version=13,
                gpu_model="A40",
                # The shared LeakSanitizer recurses in TLS lookup with CUDA LibTorch.
                # Export the static runtime's interceptors to shared libraries.
                ldflags="-static-liblsan -rdynamic",
                testopts=f"{testopts} --maxtasks 8 --ompthreads 1 --timeout 400",
                image_tag=f.image_tag,
            )
        )

    with OutputFile(f"Dockerfile.test_spack_ssmp-A40", args.check) as f:
        f.write(
            install_cp2k_spack(
                version="ssmp",
                mpi_mode="no",
                base_image="nvidia/cuda:12.9.1-devel-ubuntu24.04",
                gcc_version=13,
                gpu_model="A40",
                testopts=f"{testopts} --maxtasks 8 --ompthreads 1 --timeout 400",
                image_tag=f.image_tag,
            )
        )

    with OutputFile(f"Dockerfile.test_spack_psmp-A40", args.check) as f:
        f.write(
            install_cp2k_spack(
                version="psmp",
                mpi_mode="mpich",
                base_image="nvidia/cuda:12.9.1-devel-ubuntu24.04",
                gcc_version=13,
                gpu_model="A40",
                feature_flags="",
                testopts=f"{testopts} --maxtasks 8 --ompthreads 1 --timeout 600",
                image_tag=f.image_tag,
            )
        )

    with OutputFile(f"Dockerfile.build_spack_psmp-Mi300", args.check) as f:
        f.write(
            install_cp2k_spack(
                version="psmp",
                mpi_mode="mpich",
                base_image="rocm/dev-ubuntu-24.04:7.2.3-complete",
                gcc_version=13,
                gpu_model="Mi300",
                image_tag=f.image_tag,
                test_type="build",
            )
        )

    with OutputFile(f"Dockerfile.test_spack_psmp-A40-cusolvermp", args.check) as f:
        f.write(
            install_cp2k_spack(
                version="psmp",
                mpi_mode="mpich",
                base_image="nvidia/cuda:12.9.1-devel-ubuntu24.04",
                gpu_model="A40",
                feature_flags="-df elpa -df libtorch -df sirius -ef cusolver_mp -ef libxc_gpu",
                testopts=f"{testopts} --mpiranks 1 --ompthreads 1 --maxtasks 16 --keepalive --timeout 400",
                image_tag=f.image_tag,
            )
        )

    with OutputFile(f"Dockerfile.test_spack_performance-openmp", args.check) as f:
        f.write(
            install_cp2k_spack(
                version="psmp",
                mpi_mode="mpich",
                feature_flags="",
                image_tag=f.image_tag,
                test_type="performance-openmp",
            )
        )

    with OutputFile(f"Dockerfile.test_spack_ase", args.check) as f:
        f.write(
            install_cp2k_spack(
                version="psmp",
                mpi_mode="mpich",
                # The ASE tests run in the final container image
                feature_flags="-ase master",
                image_tag=f.image_tag,
                test_type="ase",
            )
        )

    with OutputFile(f"Dockerfile.test_spack_aiida", args.check) as f:
        f.write(
            install_cp2k_spack(
                version="psmp",
                mpi_mode="mpich",
                image_tag=f.image_tag,
                test_type="aiida",
            )
        )

    with OutputFile(f"Dockerfile.test_spack_i-pi", args.check) as f:
        f.write(
            install_cp2k_spack(
                version="psmp",
                mpi_mode="mpich",
                image_tag=f.image_tag,
                test_type="i-pi",
            )
        )

    with OutputFile(f"Dockerfile.test_spack_phonopy", args.check) as f:
        f.write(
            install_cp2k_spack(
                version="psmp",
                mpi_mode="mpich",
                image_tag=f.image_tag,
                test_type="phonopy",
            )
        )

    with OutputFile(f"Dockerfile.test_spack_python", args.check) as f:
        f.write(
            install_cp2k_spack(
                version="ssmp",
                mpi_mode="no",
                image_tag=f.image_tag,
                test_type="python",
            )
        )

    with OutputFile(f"Dockerfile.test_spack_conventions", args.check) as f:
        f.write(
            install_cp2k_spack(
                version="psmp",
                mpi_mode="mpich",
                feature_flags="--check_conventions",
                image_tag=f.image_tag,
                test_type="conventions",
            )
        )

    with OutputFile(f"Dockerfile.test_spack_coverage", args.check) as f:
        f.write(
            install_cp2k_spack(
                version="psmp",
                mpi_mode="mpich",
                feature_flags="--test_coverage",
                image_tag=f.image_tag,
                test_type="coverage",
            )
        )

    with OutputFile(f"Dockerfile.test_spack_gromacs", args.check) as f:
        f.write(
            install_cp2k_spack(
                version="psmp",
                mpi_mode="mpich",
                # The QM/MM unit test runs in the final container image
                feature_flags="-gromacs main",
                image_tag=f.image_tag,
                test_type="gromacs",
            )
        )

    with OutputFile(f"Dockerfile.test_spack_psmp-asan", args.check) as f:
        f.write(
            install_cp2k_spack(
                version="psmp",
                mpi_mode="mpich",
                feature_flags="-preset asan",
                testopts="--timeout 400",
                image_tag=f.image_tag,
            )
        )

    # End Spack/CMake based tester

    for gcc_version in 9, 10, 11, 12, 13, 14, 15, 16:
        with OutputFile(f"Dockerfile.test_gcc{gcc_version}", args.check) as f:
            f.write(install_deps_ubuntu(gcc_version=gcc_version))
            f.write(regtest("ubuntu", "ssmp"))

    with OutputFile("Dockerfile.test_arm64-psmp", args.check) as f:
        base_img = "arm64v8/ubuntu:26.04"
        libs = dict(
            with_libtorch="no",
            with_skala_ftorch="no",
            with_deepmd="no",
            with_gauxc="no",
        )
        f.write(install_deps_toolchain(base_img, **libs))
        f.write(regtest("toolchain_arm64", "psmp"))

    with OutputFile(f"Dockerfile.test_cuda_A40", args.check) as f:
        # TODO Revert A100 -> A40 once #6450 is resolved.
        f.write(install_deps_toolchain_cuda(gpu_ver="A100"))
        f.write(regtest(f"toolchain_cuda_A40", "psmp"))

    with OutputFile(f"Dockerfile.test_performance_cuda_A40", args.check) as f:
        # TODO Revert A100 -> A40 once #6450 is resolved.
        f.write(install_deps_toolchain_cuda(gpu_ver="A100"))
        f.write(performance(f"toolchain_cuda_A40"))

    with OutputFile(f"Dockerfile.build_hip_rocm_Mi100", args.check) as f:
        f.write(install_deps_toolchain_hip_rocm(gpu_ver="Mi100"))
        f.write(test_build(f"toolchain_hip_Mi100", "psmp"))

    with OutputFile(f"Dockerfile.test_manual", args.check) as f:
        f.write(install_deps_toolchain())
        f.write(manual())

    with OutputFile(f"Dockerfile.test_precommit", args.check) as f:
        f.write(precommit())

    for name in "misc", "doxygen":
        with OutputFile(f"Dockerfile.test_{name}", args.check) as f:
            f.write(test_without_build(name))


# ======================================================================================
def regtest(profile: str, version: str, testopts: str = "") -> str:
    # Use keepalive mode for GPU tests.
    if "_cuda_" in profile or "_hip_" in profile:
        testopts = f"--keepalive --timeout=400 --ompthreads=1 {testopts}"
    # Flag slow tests in debug runs.
    if profile == "toolchain" and version.endswith("dbg"):
        testopts = f"--flagslow {testopts}"
    return (
        install_cp2k(
            profile=profile, version=version, install=True, testopts=testopts.strip()
        )
        + rf"""
# Run regression tests.
# The TESTOPTS are passed in addition to the test options of the run_tests script.
ARG TESTOPTS=""
COPY ./tests ./tests
RUN /opt/cp2k/install/bin/launch run_tests ${{TESTOPTS}} 2>&1 | tee report.log; \
    grep -q '^Status:' report.log || printf "\nSummary: Regression test run failed\nStatus: FAILED\n" | tee -a report.log; \
    rm -rf /opt/cp2k/install/regtesting
"""
        + print_footer()
    )


# ======================================================================================
def test_build(profile: str, version: str) -> str:
    return install_cp2k(profile=profile, version=version) + rf"""
# Run build test.
COPY ./tools/docker/scripts/test_build.sh .
RUN ./test_build.sh "{profile}" "{version}" 2>&1 | tee report.log
""" + print_footer()


# ======================================================================================
def performance(profile: str) -> str:
    benchmark_profile = "cuda" if "_cuda_" in profile else "openmp"
    return install_cp2k(profile=profile, version="psmp", install=True) + rf"""
# Run performance test for {profile}.
COPY ./benchmarks ./benchmarks
COPY ./tools/regtesting ./tools/regtesting
COPY ./tools/docker/scripts/plot_performance.py ./tools/docker/scripts/
RUN /opt/cp2k/install/bin/launch run_benchmarks {benchmark_profile} 2>&1 | tee report.log; \
    grep -q '^Status:' report.log || printf "\nSummary: Performance test run failed\nStatus: FAILED\n" | tee -a report.log
""" + print_footer()


# ======================================================================================
def manual() -> str:
    return install_cp2k(profile="toolchain", version="pdbg", revision=True) + rf"""
# Generate manual.
COPY ./docs ./docs
COPY ./tools/input_editing ./tools/input_editing
COPY ./tools/docker/scripts/test_manual.sh .
ARG ADD_EDIT_LINKS=yes
RUN ./test_manual.sh "${{ADD_EDIT_LINKS}}" 2>&1 | tee report.log
""" + print_footer()


# ======================================================================================
def precommit() -> str:
    return rf"""
FROM docker.io/ubuntu:26.04

# Install dependencies.
WORKDIR /opt/cp2k-precommit
COPY ./tools/precommit/ /opt/cp2k-precommit/
RUN ./install_requirements.sh
ENV PATH="/opt/venv/bin:/opt/cp2k-precommit:$PATH"
{GNU_TEE}
# Install sources.
WORKDIR /opt/cp2k
COPY ./ ./

# Run precommit test.
RUN ./tools/docker/scripts/test_precommit.sh 2>&1 | tee report.log
""" + print_footer()


# ======================================================================================
def test_without_build(name: str) -> str:
    return rf"""
FROM docker.io/ubuntu:26.04

# Install dependencies.
WORKDIR /opt/cp2k
COPY ./tools/docker/scripts/install_{name}.sh .
COPY ./tools/pao-ml/requirements.txt pao-ml-requirements.txt
RUN ./install_{name}.sh
ENV PATH="/opt/venv/bin:$PATH"
{GNU_TEE}
# Install sources.
ARG GIT_COMMIT_SHA
COPY ./src ./src
COPY ./data ./data
COPY ./docs ./docs
COPY ./tools ./tools
COPY ./tests ./tests
COPY ./cmake ./cmake
COPY ./CMakeLists.txt .
RUN bash -c "if [ -n "${{GIT_COMMIT_SHA}}" ] ; then echo "git:\${{GIT_COMMIT_SHA::7}}" > REVISION; fi"

# Run test for {name}.
COPY ./tools/docker/scripts/test_{name}.sh .
RUN ./test_{name}.sh 2>&1 | tee report.log
""" + print_footer()


# ======================================================================================
def print_footer() -> str:
    return r"""
# A command is needed to create a container (e.g. for docker create).
CMD ["bash"]
ENTRYPOINT []

#EOF
"""


# ======================================================================================
def install_cp2k(
    profile: str,
    version: str,
    revision: bool = False,
    install: bool = False,
    testopts: str = "",
) -> str:
    preset, cmake_args, extra_flags = cmake_options(profile, version)
    # The installation provides the scripts launch and run_tests in /opt/cp2k/install/bin.
    if install:
        install_flags = "    --install_prefix /opt/cp2k/install \\\n"
        if testopts:
            install_flags += f"    --test_opts '{testopts}' \\\n"
        no_install_flag = ""
        lsan_copy = "COPY ./tools/spack/lsan.supp ./tools/spack/\n"
    else:
        install_flags = "    --install_prefix /opt/cp2k \\\n"
        no_install_flag = "--no_install "
        lsan_copy = ""
    output = ""
    if revision:
        output += "\n"
        output += "ARG GIT_COMMIT_SHA\n"
        output += "ENV GIT_COMMIT_SHA=${GIT_COMMIT_SHA}\n"

    # The CMake arguments are single-quoted, since their ${VAR} references are
    # expanded by build_cp2k.sh only after sourcing the toolchain setup file.
    preset_flag = f"    --preset {preset} \\\n" if preset else ""
    cmake_lines = " \\\n".join(f"      {arg}" for arg in cmake_args)
    # Debug regtests run from the installation, not the large build tree.
    cleanup = " && rm -rf ./build" if install and version.endswith("dbg") else ""
    output += rf"""
# Install CP2K sources.
WORKDIR /opt/cp2k
COPY ./src ./src
COPY ./data ./data
COPY ./tools/build_utils ./tools/build_utils
COPY ./cmake ./cmake
COPY ./CMakeLists.txt .
COPY ./CMakePresets.json .

# Compile CP2K.
COPY ./tools/make_cp2k/common.sh ./tools/make_cp2k/build_cp2k.sh ./tools/make_cp2k/
{lsan_copy}RUN ./tools/make_cp2k/build_cp2k.sh \
    --setup /opt/cp2k-toolchain/install/setup \
{preset_flag}{install_flags}    {no_install_flag}--ci_report --fail_on_warnings{extra_flags} \
    --cmake_args ' \
{cmake_lines}'{cleanup}
"""
    return output


# ======================================================================================
def cmake_options(profile: str, version: str) -> tuple[str, list[str], str]:
    """Returns the CMake preset, the CMake arguments, and further build_cp2k.sh
    flags for the given toolchain-based profile and version."""

    debug = ["-DCMAKE_BUILD_TYPE=Debug"]
    no_mpi = ["-DCP2K_USE_MPI=OFF"]
    no_openpmd = ["-DCP2K_USE_OPENPMD=OFF"]
    everything = ["-DCP2K_USE_EVERYTHING=ON"]
    default_off = ["-DCP2K_USE_DLAF=OFF", "-DCP2K_USE_PEXSI=OFF"] + no_openpmd
    # Libraries disabled for the MKL and Intel profiles
    mkl_intel_off = [
        "-DCP2K_USE_DEEPMD=OFF",
        "-DCP2K_USE_GAUXC=OFF",
        "-DCP2K_USE_SKALA_FTORCH=OFF",
        "-DCP2K_USE_MIMIC=OFF",
        "-DCP2K_USE_PEXSI=OFF",
        "-DCP2K_USE_DLAF=OFF",
    ]
    no_libtorch = ["-DCP2K_USE_LIBTORCH=OFF"]
    gnu = "native-gnu-x86_64"

    if profile == "toolchain" and version == "pdbg":
        return gnu, debug + everything + default_off, ""
    if profile == "toolchain" and version == "sdbg":
        return gnu, debug + everything + no_mpi + no_openpmd, ""
    if profile == "toolchain" and version == "psmp":
        return gnu, everything + default_off, ""
    if profile == "toolchain" and version == "ssmp":
        return gnu, everything + no_mpi + no_openpmd, ""
    if profile == "toolchain_mkl" and version == "psmp":
        args = ["-DCP2K_BLAS_VENDOR=MKL"] + everything + ["-DCP2K_USE_MPI=ON"]
        return gnu, args + no_libtorch + no_openpmd + mkl_intel_off, ""
    if profile == "toolchain_mkl" and version == "ssmp":
        args = ["-DCP2K_BLAS_VENDOR=MKL"] + everything + no_mpi
        return gnu, args + no_libtorch + mkl_intel_off, ""
    if profile == "toolchain_intel" and version == "psmp":
        args = everything + no_libtorch + no_openpmd + mkl_intel_off
        return "native-intel", args, ""
    if profile == "toolchain_intel" and version == "ssmp":
        args = everything + no_mpi + no_libtorch + mkl_intel_off
        return "native-intel", args, ""
    if profile == "toolchain_arm64" and version == "psmp":
        return (
            "native-gnu-arm64",
            everything
            + [
                "-DCP2K_USE_DLAF=OFF",
                "-DCP2K_USE_PEXSI=OFF",
                "-DCP2K_USE_ACE=OFF",
                "-DCP2K_USE_DEEPMD=OFF",
                "-DCP2K_USE_LIBTORCH=OFF",
                "-DCP2K_USE_GAUXC=OFF",
                "-DCP2K_USE_SKALA_FTORCH=OFF",
                "-DCP2K_USE_OPENPMD=OFF",
            ],
            "",
        )
    if profile.startswith("toolchain_cuda_") and version == "psmp":
        # TODO: CP2K_USE_SPLA_GEMM_OFFLOADING should get enabled automatically.
        return (
            gnu,
            [
                "-DSPLA_ROOT=${SPLA_ROOT}-cuda",
                f"-DCP2K_WITH_GPU={profile[len('toolchain_cuda_'):]}",
                "-DCP2K_USE_ACCEL=CUDA",
            ]
            + everything
            + [
                "-DCP2K_USE_DLAF=OFF",
                "-DCP2K_USE_SPLA_GEMM_OFFLOADING=ON",
                "-DCP2K_USE_PEXSI=OFF",
                "-DCP2K_USE_ACE=OFF",
                "-DCP2K_USE_DEEPMD=OFF",
                "-DCP2K_USE_PLUMED=OFF",
                "-DCP2K_USE_LIBSMEAGOL=OFF",
                "-DCP2K_USE_LIBTORCH=OFF",
                "-DCP2K_USE_GREENX=OFF",
                "-DCP2K_USE_VORI=OFF",
                "-DCP2K_USE_TREXIO=OFF",
                "-DCP2K_USE_MIMIC=OFF",
                "-DCP2K_USE_LIBFCI=OFF",
                "-DCP2K_USE_GAUXC=OFF",
                "-DCP2K_USE_SKALA_FTORCH=OFF",
                "-DCP2K_USE_OPENPMD=OFF",
                "-DCP2K_USE_SIRIUS=OFF",
            ],
            "",
        )
    if profile.startswith("toolchain_hip_") and version == "psmp":
        return (
            gnu,
            [
                f"-DCP2K_WITH_GPU={profile[len('toolchain_hip_'):]}",
                "-DCP2K_USE_ACCEL=HIP",
                "-DCP2K_USE_MPI=ON",
                "-DCP2K_USE_LIBXC=ON",
                "-DCP2K_USE_LIBINT2=ON",
            ],
            " --no_werror_dev",
        )
    if profile == "toolchain_generic" and version == "psmp":
        # No preset to keep this build generic.
        return (
            "",
            everything
            + default_off
            + ["-DCP2K_USE_GAUXC=OFF", "-DCP2K_USE_SKALA_FTORCH=OFF"],
            "",
        )
    if profile == "ubuntu" and version == "ssmp":
        # NOTE:
        #  1. libxc 5.2.3 is provided, CP2K requires libxc 7
        #  2. Spglib does not provide SpglibConfig.cmake
        return (
            gnu,
            ["-DCMAKE_BUILD_TYPE=RelWithDebInfo"]
            + everything
            + [
                "-DCP2K_USE_ACE=OFF",
                "-DCP2K_USE_DEEPMD=OFF",
                "-DCP2K_USE_DFTD4=OFF",
                "-DCP2K_USE_TBLITE=OFF",
                "-DCP2K_USE_GREENX=OFF",
                "-DCP2K_USE_LIBTORCH=OFF",
                "-DCP2K_USE_LIBXC=OFF",
                "-DCP2K_USE_MPI=OFF",
                "-DCP2K_USE_PEXSI=OFF",
                "-DCP2K_USE_SPGLIB=OFF",
                "-DCP2K_USE_VORI=OFF",
                "-DCP2K_USE_TREXIO=OFF",
                "-DCP2K_USE_LIBFCI=OFF",
                "-DCP2K_USE_GAUXC=OFF",
                "-DCP2K_USE_SKALA_FTORCH=OFF",
                "-DCP2K_USE_OPENPMD=OFF",
            ],
            "",
        )
    raise ValueError(f"Unknown combination of profile {profile} and version {version}")


# ======================================================================================
def install_deps_toolchain(
    base_image: str = "ubuntu:26.04",
    mpi_mode: str = "mpich",
    with_dbcsr: str = "",  # enabled by default
    with_gcc: str = "system",
    **kwargs: str,
) -> str:
    output = f"\nFROM docker.io/{base_image}\n\n"
    output += install_toolchain(
        base_image=base_image,
        install_all="",
        mpi_mode=mpi_mode,
        with_dbcsr=with_dbcsr,
        with_gcc=with_gcc,
        **kwargs,
    )
    return output


# ======================================================================================
def install_deps_ubuntu(gcc_version: int = 15) -> str:
    assert gcc_version > 8
    base_image = "ubuntu:26.04" if gcc_version > 14 else "ubuntu:24.04"
    output = f"\nFROM docker.io/{base_image}\n"

    if gcc_version > 13:
        output += rf"""
# Add Ubuntu universe repository.
RUN apt-get update -qq && apt-get install -qq --no-install-recommends software-properties-common
RUN add-apt-repository universe
"""

    output += rf"""
# Install Ubuntu packages.
RUN export DEBIAN_FRONTEND=noninteractive DEBCONF_NONINTERACTIVE_SEEN=true && \
    apt-get update -qq && apt-get install -qq --no-install-recommends \
    cmake \
    less \
    nano \
    make \
    ninja-build \
    wget \
    python3 \
    ca-certificates \
    gcc-{gcc_version} \
    g++-{gcc_version} \
    gfortran-{gcc_version} \
    libfftw3-dev \
    libopenblas-dev \
    libint2-dev \
    libxc-dev \
    libhdf5-dev \
    libxsmm-dev \
    libspglib-f08-dev \
   && rm -rf /var/lib/apt/lists/*

# Create links in /usr/local/bin to overrule links in /usr/bin.
RUN ln -sf /usr/bin/gcc-{gcc_version}      /usr/local/bin/gcc  && \
    ln -sf /usr/bin/g++-{gcc_version}      /usr/local/bin/g++  && \
    ln -sf /usr/bin/gfortran-{gcc_version} /usr/local/bin/gfortran

# Use toolchain to install DBCSR.
""" + install_toolchain(
        base_image=base_image,
        mpi_mode="no",
        with_dbcsr="install",
        with_gcc="system",
        with_cmake="system",
        with_ninja="system",
        with_openblas="system",
        with_libxc="no",
        with_libint="no",
        with_fftw="system",
        with_libxsmm="install",
        with_libxs="install",
        with_spglib="no",
        with_libvori="no",
        with_tblite="no",
    )

    return output


# ======================================================================================
def install_deps_toolchain_intel(base_image: str, mpi_mode: str, with_ifx: str) -> str:
    return rf"""
FROM docker.io/{base_image}

""" + install_toolchain(
        base_image="ubuntu",
        install_all="",
        mpi_mode=mpi_mode,
        with_ifx=with_ifx,
        with_mkl="",
        with_libsmeagol="",
        with_libtorch="no",
        with_skala_ftorch="no",
        with_deepmd="no",
        with_gauxc="no",
    )


# ======================================================================================
def install_deps_toolchain_mkl(mpi_mode: str) -> str:
    return r"""
FROM docker.io/intel/oneapi-toolkit:2026.2.0-devel-ubuntu26.04

# Use GNU compilers and let the toolchain build MPICH.
# Keep only MKL from the inherited oneAPI compiler/MPI search paths.
ENV CC=gcc CXX=g++ FC=gfortran F77=gfortran F90=gfortran
ENV PATH="/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin" \
    CMAKE_PREFIX_PATH="${MKLROOT}" \
    CPATH="" \
    C_INCLUDE_PATH="" \
    FI_PROVIDER_PATH="" \
    CPLUS_INCLUDE_PATH="" \
    LIBRARY_PATH="${MKLROOT}/lib" \
    LD_LIBRARY_PATH="${MKLROOT}/lib" \
    PKG_CONFIG_PATH="${MKLROOT}/lib/pkgconfig" \
    I_MPI_ROOT=""

""" + install_toolchain(
        base_image="ubuntu:26.04",
        install_all="",
        mpi_mode=mpi_mode,
        with_gcc="system",
        with_intel="no",
        with_mkl="system",
        with_openblas="no",
        with_libtorch="no",
        with_skala_ftorch="no",
        with_deepmd="no",
        with_gauxc="no",
    )


# ======================================================================================
def install_deps_toolchain_cuda(gpu_ver: str, **kwargs: str) -> str:
    deps = rf"""
FROM docker.io/nvidia/cuda:12.9.1-devel-ubuntu24.04

# Setup CUDA environment.
ENV CUDA_PATH /usr/local/cuda
ENV LD_LIBRARY_PATH /usr/local/cuda/lib64

# Disable JIT cache as there seems to be an issue with file locking on overlayfs.
# See also https://github.com/cp2k/cp2k/pull/2337
ENV CUDA_CACHE_DISABLE 1

# Install Ubuntu packages.
RUN apt-get update -qq && apt-get install -qq --no-install-recommends \
    gfortran                                                          \
   && rm -rf /var/lib/apt/lists/*

""" + install_toolchain(
        base_image="ubuntu",
        with_mpich="install",
        mpi_mode="mpich",
        enable_cuda="yes",
        with_libgint="install",
        with_sirius="install",
        gpu_ver=gpu_ver,
        **kwargs,
    )
    return deps


# ======================================================================================
def install_deps_toolchain_hip_rocm(gpu_ver: str) -> str:
    return rf"""
FROM docker.io/rocm/dev-ubuntu-24.04:7.2-complete

# Install some Ubuntu packages.
RUN apt-get update -qq && apt-get install -qq --no-install-recommends \
    hipblas                                                           \
    gfortran                                                          \
    mpich                                                             \
    libmpich-dev                                                      \
   && rm -rf /var/lib/apt/lists/*

# Remove LTO from Ubuntu's MPICH
RUN sed -i -e 's/-flto=auto//g' -e 's/-ffat-lto-objects//g' \
    /usr/lib/x86_64-linux-gnu/pkgconfig/mpich.pc \
    /usr/bin/*.mpich

# Setup HIP environment.
ENV ROCM_PATH /opt/rocm
ENV PATH ${{PATH}}:${{ROCM_PATH}}/bin
ENV LD_LIBRARY_PATH ${{LD_LIBRARY_PATH}}:${{ROCM_PATH}}/lib
ENV HIP_PLATFORM amd
RUN hipconfig

""" + install_toolchain(
        base_image="ubuntu",
        mpi_mode="mpich",
        enable_hip="yes",
        with_sirius="install",
        gpu_ver=gpu_ver,
    )


# ======================================================================================
def install_toolchain(base_image: str, **kwargs: str) -> str:
    install_args = []
    for k, v in kwargs.items():
        k = k.replace("_", "-")
        if v != "":
            install_args.append(f"    --{k}={v} \\")
        else:
            install_args.append(f"    --{k} \\")
    install_args_str = "\n".join(install_args)

    output = rf"""
# Install requirements for the toolchain.
WORKDIR /opt/cp2k-toolchain
COPY ./tools/toolchain/install_requirements*.sh ./
RUN ./install_requirements.sh {base_image}

# Install the toolchain.
RUN mkdir scripts
COPY ./tools/toolchain/scripts/VERSION \
     ./tools/toolchain/scripts/tool_kit.sh \
     ./tools/toolchain/scripts/common_vars.sh \
     ./tools/toolchain/scripts/signal_trap.sh \
     ./scripts/
COPY ./tools/toolchain/install_cp2k_toolchain.sh .
RUN ./install_cp2k_toolchain.sh \
{install_args_str}
    --dry-run

# Dry-run leaves behind config files for the followup install scripts.
# This breaks up the lengthy installation into smaller build steps.
COPY ./tools/toolchain/scripts/stage0/ ./scripts/stage0/
RUN  ./scripts/stage0/install_stage0.sh && rm -rf ./build

COPY ./tools/toolchain/scripts/stage1/ ./scripts/stage1/
RUN  ./scripts/stage1/install_stage1.sh && rm -rf ./build

COPY ./tools/toolchain/scripts/stage2/ ./scripts/stage2/
RUN  ./scripts/stage2/install_stage2.sh && rm -rf ./build

COPY ./tools/toolchain/scripts/stage3/ ./scripts/stage3/
RUN  ./scripts/stage3/install_stage3.sh && rm -rf ./build

COPY ./tools/toolchain/scripts/stage4/ ./scripts/stage4/
RUN  ./scripts/stage4/install_stage4.sh && rm -rf ./build

COPY ./tools/toolchain/scripts/stage5/ ./scripts/stage5/
RUN  ./scripts/stage5/install_stage5.sh && rm -rf ./build

COPY ./tools/toolchain/scripts/stage6/ ./scripts/stage6/
RUN  ./scripts/stage6/install_stage6.sh && rm -rf ./build

COPY ./tools/toolchain/scripts/stage7/ ./scripts/stage7/
RUN  ./scripts/stage7/install_stage7.sh && rm -rf ./build

COPY ./tools/toolchain/scripts/stage8/ ./scripts/stage8/
RUN  ./scripts/stage8/install_stage8.sh && rm -rf ./build

COPY ./tools/toolchain/scripts/stage9/ ./scripts/stage9/
RUN  ./scripts/stage9/install_stage9.sh && rm -rf ./build
""".lstrip()
    if "ubuntu:26." in base_image:
        output += GNU_TEE
    return output


# ======================================================================================
def install_cp2k_spack(
    version: str,
    mpi_mode: str,
    base_image: str = "ubuntu:26.04",
    gcc_version: int | None = None,
    gpu_model: str = "none",
    feature_flags: str = "",
    build_flags: str = "",
    ldflags: str = "",
    testopts: str = "",
    image_tag: str = "",
    test_type: str = "regression",
) -> str:
    if gcc_version is None or "fedora" in base_image:
        gcc_compilers = "g++ gcc gfortran"
    elif "opensuse/leap" in base_image:
        gcc_compilers = f"gcc gcc{gcc_version} gcc-c++ gcc{gcc_version}-c++ gcc-fortran gcc{gcc_version}-fortran"
    elif "rockylinux" in base_image:
        gcc_compilers = f"gcc gcc-c++ gcc-fortran"
    else:
        gcc_compilers = f"g++ g++-{gcc_version} gcc gcc-{gcc_version} gfortran gfortran-{gcc_version}"
    # Use the system GCC when no version is specified.
    gcc_version_flag = "" if gcc_version is None else f"-gv {gcc_version}"
    # Use external packages if possible
    use_externals = "-ue"
    if mpi_mode == "openmpi":
        use_externals = ""
    # Remove the CMake build tree within the build step to keep the images small. Regression images
    # copy only the installation, AiiDA, ASE, i-Pi, Phonopy, and Python images need only the
    # installation, and convention images keep only the issue lists used by
    # install/bin/summarize_issues.
    if test_type in (
        "aiida",
        "ase",
        "build",
        "i-pi",
        "phonopy",
        "python",
        "regression",
    ):
        cleanup = " && rm -rf ./build"
    elif test_type == "conventions":
        cleanup = " && find ./build -type f ! -name '*.issues' -delete"
    else:
        cleanup = ""
    # Keep the test report of the build step in the image, since a build fully
    # taken from cache does not print it (see also podman-worker.py of cp2k-ci)
    if test_type in ("conventions", "coverage"):
        report_log = "REPORT_LOG=/mnt/report.log "
    else:
        report_log = ""
    # Show the tested commit in the title of the coverage report
    if test_type == "coverage":
        revision = "ARG GIT_COMMIT_SHA\nENV GIT_COMMIT_SHA=${GIT_COMMIT_SHA}\n\n"
    else:
        revision = ""
    link_env = f'LDFLAGS="{ldflags}" ' if ldflags else ""
    # Assemble docker file
    output = (
        install_base_image(
            base_image=base_image,
            gcc_compilers=gcc_compilers,
            stage="build",
            test_type=test_type,
        )
        + rf"""
ARG IMAGE_TAG="{image_tag}"
ENV IMAGE_TAG="${{IMAGE_TAG}}"

# Set number CPU cores if requested
ARG NUM_PROCS=""
ENV NUM_PROCS="${{NUM_PROCS}}"

# Set number of packages built by spack in parallel
ARG NUM_PACKAGES="2"
ENV NUM_PACKAGES="${{NUM_PACKAGES}}"

ARG SPACK_CACHE="s3://spack-cache --s3-endpoint-url=http://host.containers.internal:9000"
ENV SPACK_CACHE="${{SPACK_CACHE}}"

# Build CP2K dependencies
WORKDIR /opt/cp2k
COPY ./tools/spack ./tools/spack
COPY ./tools/docker ./tools/docker
COPY ./make_cp2k.sh .
COPY ./tools/make_cp2k ./tools/make_cp2k
# Keep downloaded source archives out of the dependency layer.
RUN ./make_cp2k.sh -bd_only -cv {version} -gpu {gpu_model} {gcc_version_flag} -j${{NUM_PROCS}} -mpi {mpi_mode} -np ${{NUM_PACKAGES}} {use_externals} {feature_flags} \
    && ./spack/spack/bin/spack clean --downloads

###### Stage 2: Build CP2K ######

FROM build_deps AS build_cp2k

COPY ./CMakeLists.txt ./CMakePresets.json ./
COPY ./cmake ./cmake
COPY ./data ./data
COPY ./src ./src
COPY ./tests ./tests
COPY ./tools/build_utils ./tools/build_utils
COPY ./tools/conventions ./tools/conventions

{revision}RUN {report_log}{link_env}./make_cp2k.sh -cv {version} {gcc_version_flag} -gpu {gpu_model} -j${{NUM_PROCS}} -mpi {mpi_mode} {feature_flags}{build_flags}{cleanup}
"""
    )
    if test_type == "build":
        # Only the build is tested, e.g. if no GPU is available for a test run
        output += rf"""
# Report the successful build and check that only the GNU OpenMP runtime (libgomp) is linked
RUN test -x ./install/bin/cp2k.{version} && \
    {{ ldd ./install/bin/cp2k.{version} | grep -E "lib(g|i)?omp" || true; }} && \
    if ldd ./install/bin/cp2k.{version} | grep -q "libomp\.so"; then \
      printf "\nSummary: cp2k.{version} links the LLVM OpenMP runtime (libomp) besides libgomp.\nStatus: FAILED\n"; \
    else \
      printf "\nSummary: Compilation works fine.\nStatus: OK\n"; \
    fi

# A command is needed to create a container (e.g. for docker create)
CMD ["bash"]
"""
        return output
    if test_type == "conventions":
        # The build stage already holds everything needed and the status of the
        # test is kept near the end of the log without an install stage.
        output += rf"""
# Create entrypoint and finalise container build
WORKDIR /mnt
ENTRYPOINT ["/opt/cp2k/install/bin/launch"]
CMD ["cp2k", "--help", "--version"]
"""
        return output
    output += (
        install_base_image(
            base_image=base_image,
            gcc_compilers=gcc_compilers,
            stage="install",
            test_type=test_type,
        )
        + rf"""
WORKDIR /opt/cp2k

# Install CP2K dependencies built with spack
COPY --from=build_cp2k /opt/cp2k/spack/spack/opt/spack ./spack/spack/opt/spack

# Install CP2K
COPY --from=build_cp2k /opt/cp2k/install ./install

# Install CP2K regression tests
COPY --from=build_cp2k /opt/cp2k/tests ./tests
COPY --from=build_cp2k /opt/cp2k/src/grid/sample_tasks ./src/grid/sample_tasks

# Install CP2K/Quickstep CI benchmarks
COPY ./benchmarks/CI ./benchmarks/CI

# Do not rely only on LD_LIBRARY_PATH because it is fragile
COPY --from=build_cp2k /etc/ld.so.conf.d/cp2k.conf /etc/ld.so.conf.d/cp2k.conf
RUN ldconfig
"""
    )
    if test_type.startswith("performance-"):
        if version == "psmp":
            benchmark_profile = test_type.removeprefix("performance-")
            output += rf"""
# Install benchmark inputs for performance test
COPY ./benchmarks/QS ./benchmarks/QS
COPY ./benchmarks/QS_reference ./benchmarks/QS_reference
COPY ./benchmarks/QS_kp ./benchmarks/QS_kp
COPY ./benchmarks/QS_single_node ./benchmarks/QS_single_node
COPY ./benchmarks/QMMM/MQAE ./benchmarks/QMMM/MQAE
COPY ./tools/regtesting ./tools/regtesting
RUN mkdir -p ./tools/docker/scripts
COPY ./tools/docker/scripts/plot_performance.py ./tools/docker/scripts/

# Run CP2K performance test
RUN /opt/cp2k/install/bin/launch /opt/cp2k/install/bin/run_benchmarks {benchmark_profile} 2>&1 | tee /mnt/report.log; \
    grep -q '^Status:' /mnt/report.log || printf "\nSummary: Performance test run failed\nStatus: FAILED\n" | tee -a /mnt/report.log
"""
        else:
            sys.exit(
                f'\nERROR: Performance test runs are only supported for version "psmp", found version "{version}"\n'
            )
    elif test_type == "regression":
        output += rf"""
# Run CP2K regression test
RUN /opt/cp2k/install/bin/launch /opt/cp2k/install/bin/run_tests {testopts} 2>&1 | tee /mnt/report.log; \
    grep -q '^Status:' /mnt/report.log || printf "\nSummary: Regression test run failed\nStatus: FAILED\n" | tee -a /mnt/report.log
"""
    elif test_type == "coverage":
        output += rf"""
# Copy data from coverage analysis
COPY --from=build_cp2k /workspace /workspace

# Keep the report of the coverage test run
COPY --from=build_cp2k /mnt/report.log /mnt/report.log
"""
    elif test_type == "aiida":
        output += rf"""
# Run AiiDA-CP2K plugin tests in the final container image
COPY ./tools/docker/scripts/test_aiida.sh ./tools/docker/scripts/
RUN ./tools/docker/scripts/test_aiida.sh 2>&1 | tee /mnt/report.log
"""
    elif test_type == "ase":
        output += rf"""
# Run ASE tests for the CP2K calculator in the final container image
COPY ./tools/make_cp2k/test_ase.sh ./tools/make_cp2k/
RUN PYTEST_DEBUG_TEMPROOT=/workspace/artifacts ./tools/make_cp2k/test_ase.sh 2>&1 | tee /mnt/report.log
"""
    elif test_type == "i-pi":
        output += rf"""
# Run i-Pi tests in the final container image
COPY ./tools/docker/scripts/test_i-pi.sh ./tools/docker/scripts/
RUN ./tools/docker/scripts/test_i-pi.sh 2>&1 | tee /mnt/report.log
"""
    elif test_type == "phonopy":
        output += rf"""
# Run Phonopy test in the final container image
COPY ./tools/docker/scripts/test_phonopy.sh ./tools/docker/scripts/
RUN ./tools/docker/scripts/test_phonopy.sh 2>&1 | tee /mnt/report.log
"""
    elif test_type == "python":
        output += rf"""
# Run the direct Python package tests in the final container image
COPY ./python ./python
COPY ./docs/technologies/python.md ./docs/technologies/python.md
COPY ./tools/docker/scripts/test_python.sh ./tools/docker/scripts/
RUN ./tools/docker/scripts/test_python.sh 2>&1 | tee /mnt/report.log
"""
    elif test_type == "gromacs":
        output += rf"""
# Preserve GROMACS QM/MM test data in the final container image
COPY --from=build_cp2k /opt/cp2k/build/gromacs/src/gromacs/applied_forces/qmmm/tests /opt/cp2k/build/gromacs/src/gromacs/applied_forces/qmmm/tests
COPY --from=build_cp2k /opt/cp2k/build/gromacs/src/testutils/simulationdatabase /opt/cp2k/build/gromacs/src/testutils/simulationdatabase
COPY --from=build_cp2k /opt/cp2k/build/gromacs/share/top /opt/cp2k/build/gromacs/share/top
RUN mkdir -p /opt/cp2k/build/gromacs/build/src/gromacs/applied_forces/qmmm/tests/Testing/Temporary

# Install GROMACS/CP2K benchmarks
COPY ./benchmarks/GROMACS ./benchmarks/GROMACS

# Run GROMACS/CP2K QM/MM unit test in the final container image
COPY ./tools/make_cp2k/test_gromacs.sh ./tools/make_cp2k/
RUN ./tools/make_cp2k/test_gromacs.sh 2>&1 | tee /mnt/report.log
"""
    else:
        sys.exit(f"\nERROR: Unknown test type {test_type} specified\n")
    output += rf"""
# Create entrypoint and finalise container build
WORKDIR /mnt
ENTRYPOINT ["/opt/cp2k/install/bin/launch"]
CMD ["cp2k", "--help", "--version"]
"""
    return output


# ======================================================================================
def install_base_image(
    base_image: str,
    gcc_compilers: str,
    stage: str,
    test_type: str,
) -> str:
    if stage == "build":
        output = rf"""
ARG BASE_IMAGE="docker.io/{base_image}"

###### Stage 1: Build CP2K dependencies ######

FROM "${{BASE_IMAGE}}" AS build_deps
"""
        if "fedora" in base_image:
            output += rf"""
RUN dnf -qy install \
    cmake \
    {gcc_compilers} \
    git \
    libffi-devel \
    liblsan \
    libtool \
    make \
    patch \
    perl-core \
    pkg-config \
    python3 \
    python3-devel \
    unzip \
    wget \
    zlib-devel \
    zlib-static \
    && dnf clean -q all
"""
        elif "opensuse/leap" in base_image:
            output += rf"""
RUN zypper --non-interactive --quiet ref && \
    zypper --non-interactive --quiet in --no-recommends \
    bzip2 \
    cmake \
    diffutils \
    findutils \
    {gcc_compilers} \
    git \
    gzip \
    libssh-devel \
    libopenssl-devel \
    libtool \
    lsb-release \
    make \
    patch \
    pkgconf \
    python313 \
    python313-devel \
    unzip \
    wget \
    xz \
    zstd \
    && zypper --non-interactive --quiet clean --all
"""
        elif "rockylinux" in base_image:
            output += rf"""
RUN dnf -y install dnf-plugins-core && \
    dnf --enablerepo=crb -qy install \
    bzip2 \
    cmake \
    {gcc_compilers} \
    git \
    libtool \
    openssl-devel \
    patch \
    perl \
    procps-ng \
    python3 \
    python3-devel \
    python3-pip \
    unzip \
    wget \
    xz \
    zlib-devel \
    zlib-static \
    && dnf clean -q all
"""
        elif "ubuntu" in base_image:
            output += rf"""
ARG APT_GET="apt-get -o APT::Sandbox::User=root -qq"

RUN ${{APT_GET}} update && \
    ${{APT_GET}} install --no-install-recommends \
    bzip2 \
    ca-certificates \
"""
            if test_type == "conventions":
                output += f"    clang-tidy \\" + "\n"
            output += rf"""    cmake \
    {gcc_compilers} \
    git \
    gnupg \
"""
            if test_type == "coverage":
                output += f"    lcov \\" + "\n"
            if test_type == "conventions":
                output += f"    libomp-dev \\" + "\n"
            output += rf"""    libssh-dev \
    libssl-dev \
    libtool \
    libtool-bin \
    lsb-release \
    make \
    patch \
    pkgconf \
    python3 \
    python3-dev \
    python3-pip \
    python3-venv \
"""
            if test_type == "conventions":
                output += f"    python3-yaml \\" + "\n"
            output += rf"""    unzip \
    wget \
    xxd \
    xz-utils \
    zlib1g \
    zlib1g-dev \
    zstd \
    && rm -rf /var/lib/apt/lists/*
"""
        else:
            sys.exit(f"\nERROR: Unknown base image {base_image} specified\n")
        if "nvidia" in base_image:
            output += rf"""
# Setup CUDA environment
ENV LD_LIBRARY_PATH /usr/local/cuda/lib64

# Disable JIT cache as there seems to be an issue with file locking on overlayfs
# See also https://github.com/cp2k/cp2k/pull/2337
ENV CUDA_CACHE_DISABLE 1
"""
        if "rocm/" in base_image:
            output += rf"""
# Setup ROCm environment
ENV ROCM_PATH /opt/rocm
"""
    elif stage == "install":
        output = rf"""
###### Stage 3: Install CP2K ######

FROM "${{BASE_IMAGE}}" AS install_cp2k
"""
        if "fedora" in base_image:
            output += rf"""
RUN dnf -qy install \
    {gcc_compilers} \
    python3 \
    liblsan \
    && dnf clean -q all
"""
        elif "opensuse/leap" in base_image:
            output += rf"""
RUN zypper --non-interactive --quiet ref && \
    zypper --non-interactive --quiet in --no-recommends \
    {gcc_compilers} \
    python313 \
    && zypper --non-interactive --quiet clean --all
"""
        elif "rockylinux" in base_image:
            output += rf"""
RUN dnf -y install dnf-plugins-core && \
    dnf --enablerepo=crb -qy install \
    {gcc_compilers} \
    python3 \
    python3-pip \
    && dnf clean -q all
"""
        elif "ubuntu" in base_image:
            output += rf"""
ARG APT_GET="apt-get -o APT::Sandbox::User=root -qq"
"""
            if test_type == "gromacs":
                # GROMACS requires the shared C-library version of Python at runtime
                output += rf"""
RUN ${{APT_GET}} update && \
    ${{APT_GET}} install --no-install-recommends \
    {gcc_compilers} \
    python3 \
    python3-dev \
    && rm -rf /var/lib/apt/lists/*
"""
            else:
                output += rf"""
RUN ${{APT_GET}} update && \
    ${{APT_GET}} install --no-install-recommends \
    {gcc_compilers} \
    python3 \
    && rm -rf /var/lib/apt/lists/*
"""
        else:
            sys.exit(f"\nERROR: Unknown base image {base_image} specified\n")
        if "nvidia" in base_image:
            output += rf"""
# Setup CUDA environment
ENV LD_LIBRARY_PATH /usr/local/cuda/lib64

# Disable JIT cache as there seems to be an issue with file locking on overlayfs
# See also https://github.com/cp2k/cp2k/pull/2337
ENV CUDA_CACHE_DISABLE 1
"""
    else:
        sys.exit(f"\nERROR: Unknown stage {stage} specified\n")
    if "ubuntu:26." in base_image:
        output += GNU_TEE
    return output


# ======================================================================================
class OutputFile:
    def __init__(self, filename: str, check: bool) -> None:
        self.filename = filename
        self.check = check
        self.content = io.StringIO()
        self.content.write(f"#\n")
        self.content.write(f"# This file was created by generate_dockerfiles.py.\n")
        if "_spack_" in filename:
            self.image_tag = filename.removeprefix("Dockerfile.test_")
            usage = f"./spack_cache_start.sh; podman build --shm-size=1g -t {self.image_tag.lower()} -f ./{filename} ../../"
        else:
            self.image_tag = ""
            usage = f"podman build --shm-size=1g -f ./{filename} ../../"
        self.content.write(f"# Usage: {usage}\n#\n")

    def __enter__(self) -> "OutputFile":
        return self

    def write(self, text: str) -> None:
        self.content.write(text)

    def __exit__(self, exc_type: Any, exc_value: Any, traceback: Any) -> None:
        output_path = Path(__file__).parent / self.filename
        if self.check:
            assert output_path.read_text(encoding="utf8") == self.content.getvalue()
            print(f"File {output_path} is consistent with generator script.")
        else:
            output_path.write_text(self.content.getvalue(), encoding="utf8")
            print(f"Wrote {output_path}")


# ======================================================================================
main()

# EOF

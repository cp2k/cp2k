# Copyright Spack Project Developers. See COPYRIGHT file for details.
#
# SPDX-License-Identifier: (Apache-2.0 OR MIT)

# Recipe of https://github.com/spack/spack-packages/pull/8245 (remove when merged upstream)

from spack_repo.builtin.build_systems.cmake import CMakePackage

from spack.package import *


class MimicMcl(CMakePackage):
    """MiMiC is a high-performance framework for multiscale molecular dynamics simulations.
    MCL, or MiMiC Communication Library, enables communication between external programs
    coupled through the MiMiC framework. See https://mimic-project.org/ for further information.
    """

    homepage = "https://gitlab.com/mimic-project/mcl"
    url = "https://gitlab.com/mimic-project/mcl/-/archive/3.0.0/mcl-3.0.0.tar.gz"
    git = "https://gitlab.com/mimic-project/mcl.git"

    license("LGPL-3.0-or-later", checked_by="mkrack")

    maintainers("mkrack")

    version("master", branch="master")
    version("3.0.0", sha256="3e740582836fe90e04a693cfc5a219826bcac03217f70ea5570bad6aeafda685")

    variant("coverage", default=False, description="Enable code coverage report")
    variant("fortran", default=True, description="Build Fortran API module")
    variant("mpi_f08", default=True, description="Enable MPI F08 Fortran module", when="+fortran")
    variant("shared", default=True, description="Build using shared libraries")
    variant("tests", default=False, description="Build tests")

    depends_on("c", type="build")
    depends_on("cxx", type="build")
    depends_on("fortran", when="+fortran", type="build")

    depends_on("cmake@3.12:", type="build")
    depends_on("python@3.6:", type="build")

    # The exported CMake targets of MCL require MPI also for linking
    depends_on("mpi@2.1:")

    with when("+tests"):
        depends_on("googletest+gmock", type="build")
        depends_on("pfunit@4.4:+mpi", when="+fortran", type="build")

    requires("%gcc", when="+coverage", msg="Code coverage requires the GCC compiler")

    def cmake_args(self):
        args = [
            self.define_from_variant("ENABLE_COVERAGE", "coverage"),
            self.define_from_variant("BUILD_FORTRAN_API", "fortran"),
            self.define("DISABLE_MPI_F08", self.spec.satisfies("~mpi_f08")),
            self.define_from_variant("BUILD_SHARED_LIBS", "shared"),
            self.define_from_variant("BUILD_TESTS", "tests"),
        ]
        # libmcl links MPI only as INTERFACE, i.e. the shared library itself has unresolved
        # MPI symbols, which the macOS linker rejects unless they are resolved at load time
        # The libraries are installed in the subfolder lib/MiMiC which is not covered by the run
        # paths of dependents, thus they get absolute install names on macOS
        if self.spec.satisfies("platform=darwin"):
            args.append(self.define("CMAKE_SHARED_LINKER_FLAGS", "-undefined dynamic_lookup"))
            args.append(self.define("CMAKE_INSTALL_NAME_DIR", self.prefix.lib.MiMiC))
        return args

# Copyright Spack Project Developers. See COPYRIGHT file for details.
#
# SPDX-License-Identifier: (Apache-2.0 OR MIT)

from spack_repo.builtin.packages.elpa.package import Elpa as BuiltinElpa

from spack.package import *


class Elpa(BuiltinElpa):
    # GCC 16 honors the module's private default for BIND(C) symbols.
    patch("public-sirius-c-api.patch", when="@2026.02.002")
    # Backports the width-1 tail block fixes from ELPA branch bugfix_elpa2_65_65_64.
    patch("elpa-2026.02.002-nx1-tail-block.patch", when="@2026.02.002")
    # Propagate a failed local Cholesky / invert_trm factorization collectively
    # instead of deadlocking in the tile MPI broadcasts on one failed rank.
    patch("elpa-2026.02.002-cholesky-error-propagation.patch", when="@2026.02.002")

    def patch(self):
        super().patch()
        # ROCm 6 and later provide the rocsolver header only in the rocsolver folder
        if self.spec.satisfies("@2026.02.002 +rocm"):
            filter_file(
                r"^#include <rocsolver\.h>$",
                "#include <rocsolver/rocsolver.h>",
                "test/shared/GPU/ROCm/test_rocmFunctions.hip",
            )

    def flag_handler(self, name, flags):
        flags, env_flags, build_system_flags = super().flag_handler(name, flags)
        # MPICH built with --enable-two-level-namespace (macOS default of Spack) identifies the
        # Fortran sentinels like MPI_IN_PLACE of "use mpi" by the address of common blocks. Each
        # dylib gets its own copy of these common blocks unless it is linked with "-commons
        # use_dylibs", thus MPI_IN_PLACE is not recognized and ELPA returns wrong results.
        if name == "ldflags" and self.spec.satisfies("platform=darwin"):
            flags.append("-Wl,-commons,use_dylibs")
        return (flags, env_flags, build_system_flags)

    def configure_args(self):
        options = super().configure_args()
        # The thread affinity check uses Linux-only functions (sched_getcpu, cpu_set_t)
        if self.spec.satisfies("platform=darwin"):
            options.append("--enable-affinity-checking=no")
        return options

    def setup_build_environment(self, env: EnvironmentModifications) -> None:
        super().setup_build_environment(env)
        # Apple's /usr/bin/cpp fails with "cc: error: no input files" on the
        # "cpp ... -o /dev/stdout <file>" calls of ELPA (FORTRAN_CPP ?= cpp ...),
        # thus use the C compiler of the build which is expanded by make.
        if self.spec.satisfies("platform=darwin"):
            env.set("FORTRAN_CPP", "$(CC) -E -x c -P -traditional -Wall -Werror")

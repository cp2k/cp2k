# Copyright Spack Project Developers. See COPYRIGHT file for details.
#
# SPDX-License-Identifier: (Apache-2.0 OR MIT)

from spack_repo.builtin.packages.libfci.package import Libfci as BuiltinLibfci

from spack.package import *


class Libfci(BuiltinLibfci):
    version("0.2.0", sha256="7975bcaa55bae2de74ac99cff9d54c66fa2c5c27fdc30b9ff15542c91171cc11")

    depends_on("cmake@3.24:", type="build", when="@0.2.0:")
    depends_on("eigen@3.4:", type="build", when="@0.2.0:")

    def cmake_args(self):
        args = super().cmake_args()
        if self.spec.satisfies("@0.2.0:"):
            args.append(self.define("LIBFCI_ENABLE_ENSEMBLE", True))
            args.append(self.define("BUILD_TESTING", False))
        return args

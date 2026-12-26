# Copyright Spack Project Developers. See COPYRIGHT file for details.
#
# SPDX-License-Identifier: (Apache-2.0 OR MIT)

from spack_repo.builtin.packages.libxc.package import Libxc as BuiltinLibxc

from spack.package import *


class Libxc(BuiltinLibxc):
    # Backport of https://github.com/spack/spack-packages/pull/8651 (remove when available)
    version("7.2.2", sha256="b9adde8fd5271435eb04f5702f5932714ccde340efa7b53931da8728db02f198")

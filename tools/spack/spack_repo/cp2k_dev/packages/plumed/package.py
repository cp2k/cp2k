# Copyright Spack Project Developers. See COPYRIGHT file for details.
#
# SPDX-License-Identifier: (Apache-2.0 OR MIT)

from spack_repo.builtin.packages.plumed.package import Plumed as BuiltinPlumed

from spack.package import *


class Plumed(BuiltinPlumed):
    # Backport of https://github.com/spack/spack-packages/pull/8615 (remove when available)
    version("2.10.3", sha256="c1ffd32372a368ec02c944de1741ef4d2dd37a341c4bc487ac229401ecf5ec96")

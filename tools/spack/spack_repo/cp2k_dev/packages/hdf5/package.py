# Copyright Spack Project Developers. See COPYRIGHT file for details.
#
# SPDX-License-Identifier: (Apache-2.0 OR MIT)

from spack_repo.builtin.packages.hdf5.package import Hdf5 as BuiltinHdf5

from spack.package import *


class Hdf5(BuiltinHdf5):
    # Backport of https://github.com/spack/spack-packages/pull/8652 (remove when available)
    version(
        "2.3.1",
        sha256="83775fe2e37f50d49ad4b18a60a86158fe2641b2473cb209206f8da042aa86bc",
        url="https://github.com/HDFGroup/hdf5/releases/download/2.3.1/hdf5-2.3.1.tar.gz",
    )

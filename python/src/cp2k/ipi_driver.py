"""Use a persistent libcp2k force environment as an i-PI custom PES."""

# SPDX-License-Identifier: GPL-2.0-or-later

from __future__ import annotations

import os
from pathlib import Path
import shutil
import sys

from numpy.typing import NDArray
import numpy as np

# The i-PI custom PES loader imports this file by path, outside the package.
from cp2k import CP2K

__DRIVER_CLASS__ = "CP2KDriver"


class CP2KDriver:
    """Scalar, single-process i-PI force provider. Input and output use atomic units."""

    def __init__(self, input_file: str, output_file: str = "__STD_OUT__") -> None:
        self._runtime = CP2K()
        try:
            self._env = self._runtime.create_force_env(
                input_file=input_file, output_file=output_file
            )
        except BaseException:
            self._runtime.close()
            raise

    def __call__(
        self, cell: NDArray[np.float64], pos: NDArray[np.float64]
    ) -> tuple[float, NDArray[np.float64], NDArray[np.float64], str]:
        # i-PI stores lattice vectors in columns, pycp2k in rows.
        self._env.cell = cell.T
        self._env.positions = pos
        result = self._env.calculate(stress=True)
        assert result.forces is not None and result.virial is not None
        return result.energy, result.forces, result.virial, ""

    def close(self) -> None:
        """Close the environment and runtime if managing the driver explicitly."""
        self._runtime.close()


def main() -> None:
    """Delegate socket transport to the official i-PI custom PES runner."""
    sibling = Path(sys.executable).with_name("i-pi-py_driver")
    runner = str(sibling) if sibling.is_file() else shutil.which("i-pi-py_driver")
    if runner is None:
        sys.exit("i-pi-py_driver not found. Install pycp2k with the ipi extra.")
    os.execv(
        sys.executable,
        [sys.executable, runner, *sys.argv[1:], "-m", "custom", "-P", __file__],
    )


if __name__ == "__main__":
    main()

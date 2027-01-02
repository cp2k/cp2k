# CP2K

[![Release Status][release-badge]][release-link] [![Debian Status][debian-badge]][debian-link]
[![Fedora Status][fedora-badge]][fedora-link] [![Ubuntu Status][ubuntu-badge]][ubuntu-link]
[![Homebrew Status][homebrew-badge]][homebrew-link] [![Docker Status][docker-badge]][docker-link]
[![Spack Status][spack-badge]][spack-link] [![Conda Status][conda-badge]][conda-link]

[![License][license-badge]](LICENSE) [![Contributors][contributors-badge]][contributors-link]
[![Commits][commits-since-badge]][commits-link]

CP2K is a quantum chemistry and solid state physics software package that can perform atomistic
simulations of solid state, liquid, molecular, periodic, material, crystal, and biological systems.
CP2K provides a general framework for different modeling methods such as DFT using the mixed
Gaussian and plane waves approaches GPW and GAPW. Supported theory levels include DFT, MP2, RPA, GW,
tight-binding (xTB, DFTB), semi-empirical methods (AM1, PM3, PM6, RM1, MNDO, ...), and classical
force fields (AMBER, CHARMM, ...). CP2K can do simulations of molecular dynamics, metadynamics,
Monte Carlo, Ehrenfest dynamics, vibrational analysis, core level spectroscopy, energy minimization,
and transition state optimization using NEB or dimer method.

CP2K is written in Fortran 2008 and can be run efficiently in parallel using a combination of
multi-threading, MPI, and GPU acceleration (CUDA for NVIDIA GPUs, HIP/ROCm for AMD GPUs, and
OpenCL).

## Downloading CP2K source code

For end users, the preferred method is to go to [Releases](https://github.com/cp2k/cp2k/releases/)
and download and extract one of the versioned tarballs `cp2k-X.Y.tar.bz2`.

For developers, the preferred method is to fork the [`cp2k/cp2k`](https://github.com/cp2k/cp2k)
repository and download via `git clone`. To clone the current master (development version):

```shell
git clone https://github.com/cp2k/cp2k.git cp2k
```

To clone a release version v*x.y*:

```shell
git clone -b support/vx.y --recursive https://github.com/cp2k/cp2k.git cp2k
```

## Install CP2K

The [installation instructions](https://manual.cp2k.org/trunk/getting-started/installation.html) in
the CP2K manual provide several methods for installing CP2K with dependencies:

- [Build from Source](https://manual.cp2k.org/trunk/getting-started/build-from-source.html)
- [Build with Spack](https://manual.cp2k.org/trunk/getting-started/build-with-spack.html)
- [Install from Distribution](https://manual.cp2k.org/trunk/getting-started/distributions.html)

After installing CP2K, you can
[tune CPU binding to improve parallel performance](https://manual.cp2k.org/trunk/getting-started/parallel_run.html).

## Links

- [CP2K.org](https://www.cp2k.org) for showcases of scientific work, tutorials, exercises,
  presentation slides, etc.
- [The manual](https://manual.cp2k.org/) with descriptions of all the keywords for the CP2K input
  file
- [The dashboard](https://dashboard.cp2k.org) to get an overview of the currently tested
  architectures
- [The Google group](https://groups.google.com/group/cp2k) to get help if you could not find an
  answer in one of the previous links
- [Acknowledgements](https://www.cp2k.org/funding) for list of institutions and grants that help to
  fund the development of CP2K

## Directory organization

- [`src`](./src): The source code
- [`data`](./data): Simulation parameters e.g. basis sets and pseudopotentials
- [`docs`](./docs/): The markdown source pages for documentations that is rendered as the manual
- [`tests`](./tests): Inputs for tests and regression tests
- [`tools`](./tools): Mixed collection of useful scripts related to CP2K
- [`python`](./python): The `pycp2k` interface
- [`benchmarks`](./benchmarks): Inputs for benchmarks

[commits-link]: https://github.com/cp2k/cp2k/commits/master/
[commits-since-badge]: https://img.shields.io/github/commits-since/cp2k/cp2k/latest
[conda-badge]: https://img.shields.io/conda/vn/conda-forge/cp2k
[conda-link]: https://anaconda.org/conda-forge/cp2k
[contributors-badge]: https://img.shields.io/github/contributors/cp2k/cp2k
[contributors-link]: https://github.com/cp2k/cp2k/graphs/contributors
[debian-badge]: https://img.shields.io/debian/v/cp2k
[debian-link]: https://tracker.debian.org/pkg/cp2k
[docker-badge]: https://img.shields.io/docker/v/cp2k/cp2k?label=docker
[docker-link]: https://hub.docker.com/r/cp2k/cp2k
[fedora-badge]: https://img.shields.io/fedora/v/cp2k
[fedora-link]: https://src.fedoraproject.org/rpms/cp2k
[homebrew-badge]: https://img.shields.io/homebrew/v/cp2k
[homebrew-link]: https://formulae.brew.sh/formula/cp2k
[license-badge]: https://img.shields.io/github/license/cp2k/cp2k
[release-badge]: https://img.shields.io/github/v/release/cp2k/cp2k
[release-link]: https://github.com/cp2k/cp2k/releases
[spack-badge]: https://img.shields.io/spack/v/cp2k
[spack-link]: https://packages.spack.io/package.html?name=cp2k
[ubuntu-badge]: https://img.shields.io/ubuntu/v/cp2k
[ubuntu-link]: https://launchpad.net/ubuntu/+source/cp2k

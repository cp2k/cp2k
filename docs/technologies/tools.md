# Other Tools

This is a list of 3rd party softwares that interact with CP2K. It is migrated from the old page
"Tools for simplifying your life with CP2K" (`www.cp2k.org/tools`). For external libraries that a
CP2K build links against through CMake option, see [](./libraries.md).

```{contents} Table of Contents
```

## AiiDA Workflow and Provenance Engine

AiiDA is a flexible and scalable informatics' infrastructure to manage, preserve, and disseminate
the simulations, data, and workflows of modern-day computational science. Able to store the full
provenance of each object, and based on a tailored database built for efficient data mining of
heterogeneous results, AiiDA gives the user the ability to interact seamlessly with any number of
remote HPC resources and codes, thanks to its flexible plugin interface and workflow engine for the
automation of complex sequences of simulations.
[10.1016/j.commatsci.2015.09.013](https://doi.org/10.1016/j.commatsci.2015.09.013)

For more information see: <https://github.com/aiidateam/aiida-cp2k> and <http://aiida.net> .

## Atomic Simulation Environment

The Atomistic Simulation Environment (ASE) is a set of tools and Python modules for setting up,
manipulating, running, visualizing, and analyzing atomistic simulations. The code is freely
available under the GNU LGPL license.

The ASE comes with a plugin, a so-called calculator, for running simulations with CP2K. The source
code of the calculator is in the file
[ase/calculators/cp2k.py](https://gitlab.com/ase/ase/blob/master/ase/calculators/cp2k.py). Its
documentation can be found [here](https://docs.ase-lib.org/ase/calculators/cp2k.html).

For more information about ASE in general visit their [project page](https://ase-lib.org/).

### Appetizing Example

The ASE provides a very convenient, high level interface to CP2K. It bring about the renown Pythonic
productivity. Running a CP2K calculation can be as easy as this:

```shell
$ export ASE_CP2K_COMMAND="mpirun -n 2 cp2k.popt -s"
$ python
>>> from ase.calculators.cp2k import CP2K
>>> from ase.build import molecule
>>> calc = CP2K()
>>> atoms = molecule('H2O', calculator=calc)
>>> atoms.center(vacuum=2.0)
>>> print(atoms.get_potential_energy())
-467.191035845
```

For more examples have a look at the test suite in
[ase/test/calculator/cp2k](https://gitlab.com/ase/ase/tree/master/ase/test/calculator/cp2k). Also
check out the [comparison with pycp2k](./python.md#comparison-with-ases-shell-calculator).

```{note}
Before CP2K version 7.1.0, there was a `cp2k_shell.popt` executable separated from `cp2k.popt` that
the environment variable `$ASE_CP2K_COMMAND` must point to. Since version 7.1.0 in 2019 it has been
replaced with the `-s`/`--shell` option of the main `cp2k.popt` executable for the CP2K-shell mode.
Also, since version 2026.2 the `cp2k.popt` has become a symlink to `cp2k.psmp`; see
[](../getting-started/first-calculation.md#running-cp2k-in-the-command-line) for the explanation.
```

### Remote Usage over SSH

The ASE calculator communicate with the CP2K-shell solely over stdin/stdout pipes. Therefore, one
can launch the CP2K-shell on a remote host via ssh. For this the environment variable
`$ASE_CP2K_COMMAND` has to be setup accordingly:

```shell
export ASE_CP2K_COMMAND="ssh your-compute-host.com \"mpirun -np 2 /path/to/cp2k.popt -s\""
```

## GRRM Global Reaction Route Mapping

GRRM is the first computer program based on the SHS(ADD) algorithm for an automated exploration of
chemical reaction pathways by utilizing energies obtained from solutions of $H\Psi＝E\Psi$. GRRM
copes with long standing fundamental problems in chemistry by automated exploration of chemical
reaction pathways.

For information on GRRM visit <https://iqce.jp/GRRM/index_e.shtml>.

CP2K uses the general program interface of GRRM17. In order for the two codes to communicate
correctly you need a Python script that can be downloaded from:
<https://github.com/shiroco/CP2K-GRRM>.

## Libra: Quantum-Classical Non-Adiabatic Dynamics

- [Main Website](https://quantum-dynamics-hub.github.io/libra/index.html)
- [Github Repository](https://github.com/Quantum-Dynamics-Hub/libra-cod)
- [Documentation](https://quantum-dynamics-hub.github.io/libra-code/)
- [Tutorials](https://github.com/compchem-cybertraining/Tutorials_Libra)

## The NOMAD Repository

The NOMAD Repository ( <https://nomad-lab.eu/> ) offers uploading, downloading, sharing, assigning
DOIs, and more. Storing is guaranteed for at least 10 years. Nomad supports CP2k and its users.

## Phonopy

Phonopy is an open source package for phonon calculations at harmonic and quasi-harmonic levels.

For more information see <https://phonopy.github.io/phonopy/cp2k.html>.

## Pwtools for pre- and postprocessing

The pwtools package, written by Steve Schmerler, is a Python package for pre- and postprocessing of
atomistic calculations, mostly targeted to Quantum Espresso, CPMD, CP2K and LAMMPS. It has tools
extending numpy/scipy and a set of powerful parsers and data types for storing calculation data in a
code-agnositc manner, thereby enabling easy comparison and interchange of results from different
codes.

The project is hosted at <https://github.com/elcorto/pwtools>. Documentation can be found at
<http://elcorto.github.io/pwtools>.

### Example

This is how one can easily read in a dcd trajectory that was written by CP2K:

```shell
    $ python
    >>> from pwtools import dcd
    >>> cc,co = dcd.read_dcd_data('cp2k.dcd')
```

Afterwards `cc` will contain the unit cell parameters for each step (a,b,c,alpha,beta,gamma), and
`co` will contain the Cartesian coordinates in Angstrom.

The [dcd parser code](https://github.com/elcorto/pwtools/blob/master/src/pwtools/dcd.py) is now part
of [ASE](#atomic-simulation-environment)'s
[dcd reader for CP2K files](https://gitlab.com/ase/ase/blob/master/ase/io/cp2k.py).
[Thanks!](https://gitlab.com/ase/ase/merge_requests/1109)

## PyRETIS - rare events in Python

PyRETIS is a Python library for rare event molecular simulations with emphasis on methods based on
*transition interface sampling* and *replica exchange transition interface sampling*. Its
documentation includes
[a full example](https://www.pyretis.org/dev/examples/examples-cp2k-hydrogen.html) using CP2K.

For more information visit <http://www.pyretis.org>.

## SeeK-path: the k-path finder and visualizer

A web-tool that that provides band paths compatible with space group symmetry, and an interactive 3D
visualizer.

As part of the output a CP2K [BAND_STRUCTURE](#CP2K_INPUT.FORCE_EVAL.DFT.PRINT.BAND_STRUCTURE)
section is generated.

Goto: <https://seekpath.materialscloud.io/>

## TAMkin: A Package for Vibrational Analysis and Chemical Kinetics

TAMkin is a post-processing toolkit for normal mode analysis, thermochemistry and reaction kinetics.
It uses a Hessian computation from a standard computational chemistry program as its input. CHARMM,
CP2K, CPMD, GAMESS, GAUSSIAN, QCHEM and VASP are supported. Multiple methods are implemented to
perform a normal mode analysis (NMA). The frequencies from the NMA can be used to construct a
molecular partition function to derive thermodynamic and kinetic parameters.

For more information about TAMkin check [10.1021/ci100099g](https://doi.org/10.1021/ci100099g) or
visit <http://molmod.github.io/tamkin/>.

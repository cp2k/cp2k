# Pseudopotentials

Most GPW calculations in CP2K use norm-conserving Goedecker-Teter-Hutter ({term}`GTH`)
pseudopotentials. A pseudopotential removes chemically inactive core electrons from the explicit
electronic problem and represents their effect on the valence electrons through an effective
potential. This reduces the number of electrons and avoids the very hard core density that would
otherwise require extremely fine grids.

Pseudopotential files are selected in
[POTENTIAL_FILE_NAME](#CP2K_INPUT.FORCE_EVAL.DFT.POTENTIAL_FILE_NAME), and the actual potential is
selected for each atomic [KIND](#CP2K_INPUT.FORCE_EVAL.SUBSYS.KIND) with
[POTENTIAL](#CP2K_INPUT.FORCE_EVAL.SUBSYS.KIND.POTENTIAL):

```text
&FORCE_EVAL
  &DFT
    POTENTIAL_FILE_NAME GTH_POTENTIALS
  &END DFT
  &SUBSYS
    &KIND O
      POTENTIAL GTH-PBE-q6
    &END KIND
    &KIND H
      POTENTIAL GTH-PBE-q1
    &END KIND
  &END SUBSYS
&END FORCE_EVAL
```

Do not confuse the [POTENTIAL](#CP2K_INPUT.FORCE_EVAL.SUBSYS.KIND.POTENTIAL) *keyword* with the
identically-named [POTENTIAL](#CP2K_INPUT.FORCE_EVAL.SUBSYS.KIND.POTENTIAL_SECTION) *section* that
also defines a pseudopotential. Their distinction is that the *keyword* takes the type and name of
the potential, while the *section* takes the complete specification and data in an internal format.
Specifying only the *keyword* as is done above suffices for most practical usage. For those curious,
CP2K will resolve user-provided inputs and compose restart files with more verbose but otherwise
equivalent syntax as a new input (see [MOTION/PRINT/RESTART](#CP2K_INPUT.MOTION.PRINT.RESTART)), and
such a restart file gives a glimpse of the usage of both the *keyword* and the *section*:

```
     &KIND "O"
       POTENTIAL "GTH-PBE-q6"
       &POTENTIAL
         2 4
           2.4455430000000000E-001 2 -1.6667214800000000E+001  2.4873113199999999E+000
         2
           2.2095592000000000E-001 1  1.8337458110000000E+001
           2.1133246999999999E-001 0
         # Potential name: GTH-PBE-Q6 for element symbol: O
         # Potential read from the potential filename: GTH_POTENTIALS
       &END POTENTIAL
     &END KIND
     &KIND "H"
       POTENTIAL "GTH-PBE-q1"
       &POTENTIAL
         1
           2.0000000000000001E-001 2 -4.1789004399999996E+000  7.2446330999999997E-001
         0
         # Potential name: GTH-PBE-Q1 for element symbol: H
         # Potential read from the potential filename: GTH_POTENTIALS
       &END POTENTIAL
     &END KIND
```

The suffix `q6` in `GTH-PBE-q6`, for example, means that six valence electrons are treated
explicitly. The chosen basis set should match this valence configuration; for oxygen, the common
basis sets with the same suffix in the full name like `DZVP-MOLOPT-GTH-q6` can be used. If some
pseudopotentials without corresponding basis sets, or vice versa, are spotted in the built-in data
files, consult developers for help.

## Choosing a Pseudopotential

Use a pseudopotential generated for the exchange-correlation functional family used in the
calculation. For example, `GTH-PBE-q6` is a natural choice for PBE calculations with oxygen. Mixing
functional families can be acceptable for exploratory work in some cases, but it is not a systematic
route to high accuracy.

The CP2K data directory contains several pseudopotential libraries:

- `GTH_POTENTIALS` contains widely used GTH potentials for common GPW calculations.
- `POTENTIAL_UZH` contains the UZH protocol GTH potentials designed to be used with matching UZH
  basis sets.
- `NLCC_POTENTIALS` and `GTH_SOC_POTENTIALS` contain more specialized potentials.
- `HF_POTENTIALS` contains GTH potentials fitted to Hartree-Fock atoms (`GTH-HF-q<n>`, H-Rn without
  La-Lu), for RPA, MP2 and hybrid-functional calculations. Use them with the matching basis sets of
  `BASIS_QZ_RPA` (`QZ-RPA` for the potential with the alias `GTH-HF`, `QZ-RPA-q<n>` for a further
  potential `GTH-HF-q<n>`).
- `HF_SOC_POTENTIALS` contains the same potentials with spin-orbit coefficients, for `&DFT &SOC`, in
  the same way as `GTH_SOC_POTENTIALS` belongs to `GTH_POTENTIALS`.
- `ECP_POTENTIALS` contains effective core potentials for Gaussian integral based calculations.

For new GPW production inputs, prefer a matching UZH protocol pair from `POTENTIAL_UZH` and
`BASIS_MOLOPT_UZH` when it is available for the element and functional family. The older
`GTH_POTENTIALS` library remains important for reproducing established calculations and for cases
where a matching UZH setup is not available.

For all-electron calculations, use `POTENTIAL ALL` together with an all-electron basis set and the
GAPW method:

```text
&KIND O
  BASIS_SET SVP-MOLOPT-GGA-ae
  POTENTIAL ALL
&END KIND
```

## UPF Collections and Regression Data

SSSP is a curated selection from several pseudopotential families, not a pseudopotential type. Its
collections contain norm-conserving, ultrasoft and PAW datasets. The UPF format stores these
different types, whose calculation support depends on the CP2K implementation and Gaussian basis.

`tests/QS/regtest-upf/` contains a supplemented PBE H USPP for offline regressions of the inverse
orbital representations. It originates from PSLibrary 1.0.0 and was selected by SSSP v2.0 PBE
Precision. The adjacent `SOURCE` file records its preparation, checksums, attribution and license.
The file is regression data and is not installed in the standard CP2K data directory.

The optional installer under `tools/pseudopotentials/` combines original SSSP NC/PAW files with
prepared USPPs from a checksum-pinned external release. The original UPF hash identifies the
matching USPP, preserving the SSSP selection. A selection index records the installed file
locations. Additional non-SSSP USPPs and complete original collections remain separately selectable.
The external catalog distinguishes compatible generator replays from auxiliary reconstructions and
records their atomic checks. Calculation support still depends on the method and Gaussian basis.
Choose a writable external destination. Downloads do not run automatically. See the
[download and preparation instructions](https://github.com/cp2k/cp2k/blob/master/tools/pseudopotentials/README.md).
SSSP plane-wave cutoffs are not Gaussian-basis or Quickstep multigrid recommendations.

## Consistency Checks

Useful checks when setting up a calculation are:

- The basis set and pseudopotential should be available in the files named in the `DFT` section.
- The pseudopotential valence charge should match the basis set suffix where such a suffix is used.
- The exchange-correlation functional should be consistent with the pseudopotential family.
- For heavy elements, decide whether a large-core, medium-core, small-core, or all-electron
  description is appropriate for the property of interest.

For a tested minimal GPW input using GTH pseudopotentials, see
[](../../getting-started/first-calculation).

## See Also

- <https://en.wikipedia.org/wiki/Pseudopotential>
- [Goedecker-Teter-Hutter (GTH) pseudopotentials](https://htmlpreview.github.io/?https://github.com/cp2k/cp2k-data/blob/master/potentials/Goedecker/index.html)
- [](./basis_sets.md#cp2k-basis-browse-basis-sets-and-pseudos)
- [](#Goedecker1996)
- [](#Hartwigsen1998)
- [](#Krack2005)
- [](#Iannuzzi2026)
- [](#Mirhosseini2026)

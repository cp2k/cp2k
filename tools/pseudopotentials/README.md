# SSSP downloads and UPF data preparation

SSSP is a curated selection from several pseudopotential families, not a pseudopotential type. Its
collections contain norm-conserving, ultrasoft and PAW datasets in UPF format.

Keep downloaded collections outside the source and installed data trees. The supplemented H USPP
under `tests/QS/regtest-upf/` is an offline regression input originating from PSLibrary 1.0.0 and
selected by SSSP v2.0 PBE Precision. Its adjacent `SOURCE` file records the preparation and license.
It is not installed in the CP2K data directory.

## Install a selection with prepared USPPs

Choose a writable directory outside the source or installed data tree, for example:

```bash
python3 tools/pseudopotentials/fetch_sssp.py \
  "$HOME/.cache/cp2k/upf" --install --library pbe-prec
```

This installs unchanged NC and PAW files from SSSP. Each selected USPP is replaced by its
supplemented counterpart from the fixed
[inverse-uspp v0.3.0 prerelease](https://github.com/DCM-Uni-Paderborn/inverse-uspp/releases/tag/v0.3.0).
`inverse_uspp_release.json` pins its catalog and archive checksums. Matching the original UPF hash
preserves the SSSP functional, valence partition and Efficiency/Precision selection.

Original NC/PAW files and unchanged SSSP cutoff metadata reside under
`DIRECTORY/{pbe,pbesol}/{efficiency,precision}/`. Prepared USPPs are stored once under
`DIRECTORY/prepared-uspp/v0.3.0/`, together with their catalog, source information and license. Each
selection directory contains `selection.json`, which maps the original filenames to actual file
locations relative to that directory. Use these explicit locations in CP2K input. The index does not
automatically select a potential or basis in a calculation.

The prepared collection stores the SSSP selection under `data/{pbe,pbesol}/sssp/`. Add
`--additional-uspp` to install non-SSSP PSLibrary and GBRV USPPs for the selected functionals. They
reside under `data/{pbe,pbesol}/additional/{pslibrary,gbrv}/` and do not replace the SSSP selection.
Other functionals in the external release are outside this SSSP installer's scope.

The prerelease distinguishes compatible generator replays (route 3) from explicitly auxiliary
reconstructions (route 4). Original potential, projector, augmentation and core fields are retained.
All 860 release files passed development-reader and atomic inverse checks. This does not establish
all system calculations or the reduced one-center identities. Auxiliary reconstructions require the
original functional's density, metric, kinetic-energy and geometry corrections.

The 76 SSSP USPPs with nonzero NLCC also supply an explicitly prescribed orbital-rescaling core
kinetic density. This auxiliary meta-GGA prescription retains the original potential and core
charge. It is not recovered generator core tau. The other ten SSSP USPPs need no such addition.
Their selected occupations and reference sources are recorded in the catalog. External core
references are installed under `inputs/core-kinetic/` for the selected files.

## Optional core data for kinetic energy density functionals

Use either option or both in a fresh destination. The installer matches each supplement to the
SHA-256 of the original UPF and records the installed file in `selection.json`.

```bash
python3 tools/pseudopotentials/fetch_sssp.py \
  "$HOME/.cache/cp2k/upf-core" --install --library pbe-prec --nc-core --paw-core
```

- `--nc-core` selects a tabulated positive-amplitude model for the 40 distinct NC files with nonzero
  NLCC. The installer writes `PP_TAUMOD` in Hartree per cubic bohr and preserves the original signed
  core charge and operator tables. NC files without this field use the valence kinetic energy
  density alone. `prepared-nc-core/` contains these UPFs and the
  [NC core catalog](https://github.com/DCM-Uni-Paderborn/inverse-uspp/releases/tag/nc-core-v0.1.0).
- `--paw-core` supplies complete frozen-core orbitals for the selected La, Pt, Pa and U PAW files in
  `prepared-paw-core/v0.1.0/`. The
  [PAW core release](https://github.com/DCM-Uni-Paderborn/inverse-uspp/releases/tag/paw-core-v0.1.0)
  supplements only the GIPAW core-orbital table. Other PAW files remain unchanged.

## Download original collections

From the CP2K repository root, choose a writable directory outside the source or installed data
tree, for example:

```bash
python3 tools/pseudopotentials/fetch_sssp.py \
  "$HOME/.cache/cp2k/sssp/2.0" --library pbe-prec
```

This verifies the archive against `sssp_v2_archives.json`, retains it as a cache, and extracts the
original archive contents below `DIRECTORY/pbe-prec/`, retaining the upstream directory layout. The
PBE Precision UPFs are in `pbe-prec/mix-sssp-prec-pbe-lib-v2/library/`. Select `pbe-eff`,
`pbe-prec`, `pbesol-eff` or `pbesol-prec`; repeat `--library` for several collections or omit it for
all four.

Use `--install --uspp-source original` without core supplements to install all unchanged original
UPFs under `DIRECTORY/{pbe,pbesol}/{efficiency,precision}/`, together with the original cutoff
metadata and a selection index. Use a separate destination when changing the source mode or prepared
release. Installation removes newly downloaded archives and temporary files. Existing files with
different contents are rejected. The prepared mode still downloads complete source archives before
selecting their NC/PAW files, so filtering the installation does not reduce that archive transfer.

Neither mode runs automatically during a calculation, configuration, build or installation. Do not
redirect `CP2K_DATA_DIR` to a cache containing only UPFs: the standard basis and potential files
must remain available. Use explicit paths when referring to external original UPFs.

## Prepare missing USPP partial waves

`add_upf_full_waves.py` handles scalar ultrasoft UPF 2.0.1 files without spin-orbit or PAW flags. It
is a verifier and supplementer, **not an automatic converter for every SSSP potential**.

1. Obtain the original potential's recipe and compatible generator version.
1. Replay the generator while requesting projector-indexed AE and PS partial waves. For the supplied
   H example, use Quantum ESPRESSO `qe-6.3` and `lsave_wfc=.true.` in `&inputp`.
1. Compare the replay with the original and add the verified full-wave block:

```bash
python3 tools/pseudopotentials/add_upf_full_waves.py \
  "$HOME/.cache/cp2k/sssp/2.0/pbe-prec/mix-sssp-prec-pbe-lib-v2/library/H.us.pbe.z_1.ld1.psl.v1.0.0-high.upf" \
  /path/to/generated-H.upf \
  /path/to/prepared/H.us.pbe.z_1.ld1.psl.v1.0.0-high-full-waves.upf
```

The prepared output's parent directory must already exist and the output file must not exist. The
tool does not run the external generator. It requires agreement of the original mesh, quadrature,
potential, projectors and augmentation with the replay; only the atomic guess waves and density
allow roundoff differences. Original bytes are retained apart from the `has_wfc` flag, and
`PP_FULL_WFC` is added. Missing core kinetic data are not inferred.

Keep generated data in a separate working directory. Preserve the original collections and record
the preparation, checksums and licensing alongside supplemented files.

## Use the supplied H example

For a CP2K version with the native inverse-USPP implementation, select the regression dataset using
an explicit path to the source tree:

```text
&KIND H
  POTENTIAL UPF /path/to/cp2k/tests/QS/regtest-upf/H.us.pbe.z_1.ld1.psl.v1.0.0-high-full-waves.upf
&END KIND
```

For LDA or GGA, `DIRECT` uses the original USPP data. The inverse representations additionally need
complete projector-indexed reference waves. PAW retains its one-center corrections in every
representation.

Choose and converge a compatible Gaussian basis, grid and response settings for the intended
calculation. SSSP plane-wave cutoffs are not GPW multigrid or Gaussian-basis recommendations. The
deliberately small H2 regression checks implementation consistency, not production convergence or
the accuracy of the complete SSSP collections.

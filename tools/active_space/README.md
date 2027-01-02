# Active-space clients for CP2K

Select `AS_SOLVER SOCKET` in `DFT / ACTIVE_SPACE` for any external solver. `AS_SOLVER QISKIT`
remains an alias. CP2K listens on the Unix socket and controls the embedding iterations. The client
chooses the method. For example, in the run directory:

```sh
python3 "$CP2K_ROOT/tools/active_space/run-embedding.py" --client vqe --two-qubit-reduce -- cp2k.psmp -i input.inp -o cp2k.out
```

Choose `--client sci`, `sqd`, `vqe`, `fci`, `cisd`, `dmrg` or `pybest`. Put client options before
`--` and the complete CP2K command (including any MPI launcher) after it. Run the wrapper once, not
once per MPI rank. Use one directory per calculation and the same host for the client and CP2K's
socket rank. The wrapper refuses an existing socket path. Set `--socket` to match `SOCKET / HOST`
for a nondefault path. The Python interpreter running the wrapper also runs the bundled client.
External `--client fci` uses PySCF by default. For the built-in LibFCI solver, use `AS_SOLVER FCI`
and start CP2K without the wrapper.

Use `--client-command` instead of `--client` for any program implementing the CP2K socket protocol:

```sh
python3 "$CP2K_ROOT/tools/active_space/run-embedding.py" --client-command /path/to/venv/bin/python my_solver.py --client -- cp2k.psmp -i input.inp
```

The launcher passes everything between `--client-command` and the first `--` directly to the
operating system as an argument list. It does not invoke a shell or append options. For a custom
socket, put `--socket PATH` before `--client-command` for the launcher's path check and configure
the same path in the client and CP2K. The launcher waits for both programs to finish and stops the
other process group if either program fails. The client must handle its own connection timeout.

## Classical selected configuration interaction

Alternatively, start CP2K with `AS_SOLVER SOCKET` and run the client in a second terminal in the
same run directory. The default method needs Python 3.10 or later, NumPy 2 and SciPy. It does not
import Qiskit or PySCF.

```sh
python3 -m pip install 'numpy>=2' 'scipy>=1.13'
python3 "$CP2K_ROOT/tools/active_space/client-sci.py" --determinants 1024 --output state.npz
```

For a small example replace `AS_SOLVER FCI` with `AS_SOLVER SOCKET` in a copy of
`tests/QS/regtest-as-fci/h4_as_fci.inp`. Use `--determinants 225` for the full dimension. Pass
`--socket` if changing the Unix socket path from `embedding_socket`. The client waits up to `--wait`
seconds for the socket. Only real, partially occupied restricted singlet spaces are supported.
Single-spin occupations use signed 64-bit masks for up to 63 spatial orbitals.

## Adaptive selection

Start with the lowest-index orbitals doubly occupied. Rank spatial occupations by the squared
external Hamiltonian residual summed over spin assignments and divided by their number. Add complete
groups at zero spin projection whenever they fit. This preserves spin symmetry. The initial
selection uses couplings to the reference. If needed, a second pass uses the retained off-diagonal
part of the Hamiltonian applied to the reference. Fill a last odd slot with the remaining closed
shell of lowest diagonal one-body energy. Use `--initial 1` for the reference alone. With the
default `--adaptive 3` and a budget of 1024, the initial limit is 128 and the next limits are 256,
512 and 1024. The actual space can be smaller. If the full zero-spin-projection space fits within
the budget, the solver includes it directly.

Each expansion solves for the lowest singlet in the current space with a spin penalty, then ranks
occupations connected by single and double substitutions. The sparse projected Hamiltonian and
connected substitutions can still require substantial memory. The printed residual checks the
unshifted projected eigenproblem, not truncation error. Check convergence with the budget.

## Threshold selection

With PySCF installed, `--backend pyscf` (alias `--pyscf`) replaces the determinant budget and
residual expansions with `selected_ci_spin0.SCI`. Use `--coeff-cutoff` (default 0.005) and
`--select-cutoff` (default 0.00005) for independent control of retention and selection. Its product
space need not be spin complete. Tighten the thresholds or use the adaptive solver if the spin check
fails.

## CI with vibe-qc

Use an environment with the optional
[vibe-qc solvers](https://vibyverse.com/vibe-qc/docs/user_guide/non_hf_solvers.html) and their
native C++ extension (tested with 0.19.15), NumPy 2 and SciPy. PySCF is not required. The clients
use real orbitals. SCI and CISD require restricted singlets. CP2K supplies the fixed active
orbitals, so full CI in this space is CASCI. For example:

```sh
python3 "$CP2K_ROOT/tools/active_space/run-embedding.py" --client fci --backend vibe -- cp2k.psmp -i input.inp
```

- `--client fci --backend vibe` searches the lowest `--search-roots` states with zero spin
  projection for `--nroots` singlets. The search defaults to `--nroots` (one by default). Increase
  it if a triplet lies below a desired singlet. For example,
  `--search-roots 4 --nroots 2 --state-avg` averages the two lowest singlets among four roots. The
  weights are fixed and equal. The client fails if too few roots pass the spin check. The NPZ
  records their zero-based `root_indices`.
- `--client fci --backend vibe --uhf` accepts both spin channels of high-spin ROKS or UKS. For
  example, replace `AS_SOLVER FCI` with `AS_SOLVER SOCKET` in a copy of
  `tests/QS/regtest-as-fci/h3_as_fci_roks.inp` or `h3_as_fci_uks.inp`. The client selects the lowest
  `--nroots` states at fixed spin projection and reports ⟨S²⟩ without filtering. Omit
  `--search-roots` and `--spin-analysis` in this mode.
- `--client sci --backend vibe --determinants 100` uses variational selected CI without a
  perturbative energy correction. The target can be exceeded or the selection can stop early, unlike
  the hard budget of `--backend native`. Check convergence and spin purity as the target changes.
- `--client cisd` uses single and double excitations from the lowest-index doubly occupied orbitals
  with the vibe-qc backend. The reference depends on the active orbital order.

## Density matrix renormalization group with block2

The optional [block2](https://block2.readthedocs.io/) client computes a ground state in the active
orbitals supplied by CP2K. It needs NumPy, SciPy and block2 (tested with 0.5.4). For example,
replace `AS_SOLVER FCI` with `AS_SOLVER SOCKET` in a copy of `tests/QS/regtest-as-fci/h4_as_fci.inp`
and run

```sh
python3 -m pip install block2
python3 "$CP2K_ROOT/tools/active_space/run-embedding.py" --client dmrg --backend block2 \
  --bond-dimension 512 --sweeps 20 --checkpoint state.mps --output state.npz \
  -- cp2k.psmp -i input.inp -o cp2k.out
```

Use at least three spatial orbitals. One spin channel selects a spin-adapted SU(2) singlet. Add
`--uhf` for two channels (high-spin ROKS or UKS). This defaults to fixed spin projection (SZ) using
both embedding potentials, all three integral blocks and the alpha-beta overlap for ⟨S²⟩. Check for
spin contamination. With common orbitals and spin-independent integrals and potentials,
`--uhf --symmetry su2` targets the specified total spin and returns the densities of the
highest-weight component. Spin-dependent ROKS potentials require SZ.

The defaults are 128 states per bond, 16 sweeps and one thread (`--threads`). The final two sweeps
use one-site optimization without noise. The client checks their energy difference (`--energy-tol`,
default 1e-8 Ha). Optionally bound the last two-site discarded weight with `--max-discarded-weight`.
Increase the bond dimension separately to check truncation error. The NPZ records `sweep_energies`,
`discarded_weight` and the full fixed-projection dimension. For DMRG the common `projected_residual`
field and optional `--residual-tol` refer to the absolute sweep energy change in hartree, not a CI
residual norm.

`--checkpoint FILE` saves the matrix product state (MPS) after each validated solution and reuses it
for the next embedding potential. To resume in another run add `--restart FILE`. Use trusted
checkpoints with the same block2 version, symmetry, spin populations and orbital ordering. CP2K
manages its own SCF restart separately.

## Pair coupled cluster doubles with PyBEST

Use Python 3.11 or later with a compatible [PyBEST wheel](https://pypi.org/project/pybest/). For a
four-electron example in six active orbitals, run in a fresh directory with `CP2K_ROOT` pointing to
the CP2K source tree. The client refuses an existing `pybest-temp` directory because PyBEST can
remove it at program exit even if its import fails.

```sh
python3 -m pip install 'pybest[einsum]==2.2.0'
sed 's/AS_SOLVER FCI/AS_SOLVER SOCKET/' "$CP2K_ROOT/tests/QS/regtest-as-fci/h4_as_fci.inp" > h4.inp
python3 "$CP2K_ROOT/tools/active_space/run-embedding.py" --client pybest --method oo-pccd --output state.npz -- cp2k.psmp -i h4.inp -o h4.out
```

Both [pCCD methods](https://fizyka.umk.pl/~pybest/pybest-v2.2.0/user_pccd.html) require a real
restricted singlet. The initial reference doubly occupies the first active orbitals in CP2K order.
`--method pccd` (default) keeps these orbitals fixed. `--method oo-pccd` optimizes rotations within
the active space and starts each subsequent step from the previous orbitals. The solution can depend
on the initial orbitals.

The client returns the active energy and spin-summed response density in the original CP2K basis.
The NPZ includes `method`, the orbital coefficients `orbitals` in that basis and the symmetrized
two-particle response density. `determinants` counts all configurations with only empty or doubly
occupied orbitals in the solver basis. Counts beyond the unsigned 64-bit range are stored as decimal
strings. The residual combines the pair amplitude and Lagrange multiplier equations and, for
OO-pCCD, the orbital gradient. The client rejects unconverged orbital optimizations. Check embedding
convergence separately in the CP2K output.

## Embedding results

Each new potential triggers a fresh solve. CP2K receives the active energy without the inactive
constant and the spin-summed one-particle matrix. The optional NPZ saves the latest potential and
integrals (`h1`, `eri`, chemists' convention), `inactive`, active `energy`, `rdm1`, spin blocks
`rdm1s`, spin-summed `rdm2`, `determinants`, `spin_square` and `projected_residual`. The last step
need not be converged. Check CP2K's embedding convergence.

Run `python3 -m unittest discover -s tools/active_space` from the source directory. Install PySCF
for independent full configuration interaction references.

## Variational quantum eigensolver

Install the optional packages in a Python 3.12 or 3.13 environment:

```sh
python3 -m pip install -r "$CP2K_ROOT/tools/active_space/requirements.txt"
python3 "$CP2K_ROOT/tools/active_space/client-vqe.py" --two-qubit-reduce --output state.npz
```

The default follows the ground-state UCCSD workflow of the archived `client-vqe-ucc.py` example
linked below. It uses Qiskit Nature and a local, noiseless statevector estimator, without qEOM or
hardware jobs. The reference occupies the lowest-index orbitals of each spin in the supplied order.
The parity mapping optionally removes two fixed parity qubits.

Choose a fixed circuit or an operator pool for ADAPT-VQE with `--ansatz`:

- `uccsd` (default) includes single and double excitations.
- `puccd` moves electron pairs together.
- `puccsd` uses generalized spin-adapted paired singles and doubles.
- `succd` reduces the set of doubles using spin-flip symmetry.

Fixed circuits use one layer by default. L-BFGS-B starts at zero amplitudes and reuses the previous
optimum for each new embedding potential. Vary `--reps` to check convergence.

With `--adapt`, each new potential starts a fresh operator selection from the Hartree-Fock
reference. The operator order and parameter count can change. For example:

```sh
python3 "$CP2K_ROOT/tools/active_space/run-embedding.py" --client vqe --adapt --ansatz uccsd --two-qubit-reduce -- cp2k.psmp -i input.inp
```

Qiskit stops when the maximum absolute pool gradient falls below `--adapt-gradient` (default 1e-7)
or the energy change falls below `--adapt-energy` (default 1e-12 Ha). In the latter case it returns
the preceding circuit. A cyclic selection, exhaustion of `--adapt-maxiter` (default 100), or no
selectable operator at the first step raises an error. `--maxiter` limits each L-BFGS-B optimization
separately. The optional NPZ saves `ansatz`, `adapt`, `initial_point` (empty for ADAPT) and
`parameters`. For ADAPT it also saves `adapt_iterations`, `adapt_max_gradient` and the parameterized
circuit as QPY bytes in `circuit_qpy`.

PySCF contracts the optimized statevector to obtain the densities and check the energy. It does not
solve the eigenproblem. Use only small spaces as the statevector grows exponentially. Compare energy
and density against FCI where feasible. A variational minimum need not be an exact eigenstate. The
full residual norm is reported but only enforced with an explicit `--residual-tol`. The default
singlet check applies to restricted calculations. Only `uccsd` supports two spin channels with
`--uhf`, with the same spin conventions and limitations as the FCI client below.

## Sample-based quantum diagonalization

For a separate environment with the optional Qiskit client, install the packages from
`tools/active_space/requirements.txt` with Python 3.12 or 3.13. Use the same CP2K input and run the
following instead of the classical client.

```sh
python3 "$CP2K_ROOT/tools/active_space/client-sqd.py" --shots 16384 --time 2 --output state.npz
```

The simulator prepares the lowest-index occupied determinant in the supplied orbital order and
samples a symmetric product formula for time evolution under the current double-factorized
Hamiltonian. This selects configurations, not a ground state. Qiskit SQD includes the reference,
symmetrizes spin strings, performs configuration recovery and diagonalizes in the sampled space with
the original integrals. The seed is reused across embedding iterations. Simulation cost grows
combinatorially with the size of the fixed-particle space.

Alternatively use `--counts counts.json` with Qiskit counts such as `{"001001": 40, "010010": 8}`
for three orbitals and two electrons. Provide one untapered Jordan-Wigner bitstring per key, beta
left, alpha right, orbital zero at the right of each block. At least one shot must have the correct
populations. The same counts are reused for every potential update. Only use counts for the same
fixed orbital basis, including its ordering. The client never submits quantum hardware jobs.

The NPZ also contains packed Qiskit `samples`. Test sampling errors by varying shots, seed,
evolution time and batch size. `--max-dim` limits the number of strings per spin, not the product.

### Spin-complete sampling

Pass `--spin-complete 1024` to limit the **total** basis to 1024 determinants instead of forming a
Cartesian product. The client discards shots with incorrect electron counts, pools the remaining
counts by spatial occupation and keeps the reference first. It adds occupations by decreasing
frequency, including every spin assignment at zero spin projection, stopping before the next
occupation would exceed the budget. A single occupation can exhaust the budget. Increase it if only
the reference survives. This mode uses all valid shots, without configuration recovery. Do not
combine it with `--batch-size`, `--batches`, `--iterations` or `--max-dim`.

Use `--adaptive 3` together with `--spin-complete 1024` to initialize the same three classical
expansions as in the SCI client, starting with at most 128 determinants selected by frequency.
Unmeasured occupations can then enter without additional samples. This does not reduce the memory
needed for state-vector simulation.

## Local spin analysis

For restricted singlets all clients accept `--spin-analysis` to print local spins, natural
occupations and single occupancies at each step. The NPZ also saves these quantities, the cumulant
and the one-based center labels. To analyze the last saved state after checking CP2K convergence,
run

```sh
python3 "$CP2K_ROOT/tools/active_space/local_spin.py" state.npz --output spin.npz
```

By default each active orbital is a center. With `--centers spin_centers.dat`, put one center per
line, e.g. `1..3 7` for indices 1, 2, 3 and 7. Ranges are inclusive and one-based. Groups must be
disjoint. Unassigned indices form a final center.

For an atomic orbital (AO) partition also pass `--orbitals orbitals.dat --overlap overlap.csr`.
Indices in the centers file then refer to AOs. Use the same CP2K calculation and print exactly the
active columns in solver order with DFT / PRINT / MO, COEFFICIENTS and NDIGITS 14. The last
spherical block is used. Set S_CSR_WRITE to BINARY and UPPER_TRIANGULAR with a tight threshold. Use
the native-endian, four-byte-record-marker file on the same platform. The client contracts the
overlap with the orbitals in blocks and verifies orthonormality. The socket alone does not provide
the orbitals or AO overlap. Use offline analysis when files are still being written.

The diagonal contains local spin squared. Off-diagonal elements are spin correlations in the
[Mayer-Matito partition](https://doi.org/10.1039/C004427J) in units of hbar squared. For restricted
singlets the two-body cumulant determines the off-diagonal entries. The diagonal also includes the
one-body correction. Closed shells cancel. These are not raw spin products over spatial domains. The
AO analysis uses one-sided Mulliken weights paired with their transposes. Check sensitivity to the
basis and the choice of centers.

## Full configuration interaction reference

Use `client-fci.py` with PySCF (default) or vibe-qc for small reference problems on the same socket.
It targets restricted singlets by default. For example, `--nroots 2` computes two states but returns
the ground-state energy and density. Add `--state-avg` to return the arithmetic means of both
energies and density matrices. Root energies, spin squares and residuals are saved separately.
Residuals refer to individual eigenvectors, not an averaged wave function. An average over roots
assumes that the same set of states remains relevant throughout embedding. With PySCF,
`--print-ci 0.001` prints configurations above the coefficient threshold, in ascending orbital order
with 0, u, d and 2 denoting empty, alpha, beta and doubly occupied orbitals.

Use `--uhf` with either FCI backend for two spin channels. CP2K supplies the multiplicity, the two
one-body operators, three two-electron blocks and the alpha-beta overlap. The spin projection is
fixed by the multiplicity. Total spin need not be pure. The client returns separate densities. In
the NPZ the first axis of `h1`, `rdm1` and `rdm1s` is alpha, beta. For `eri` and `rdm2` it is
alpha-alpha, alpha-beta, beta-beta. Local spin analysis requires a common restricted basis.

For the embedding framework and earlier FCI and variational examples see
[Battaglia et al.](https://doi.org/10.1038/s41524-024-01477-2) and the associated
[Materials Cloud data](https://doi.org/10.24435/materialscloud:47-6g).

## Molecular response at fixed AO densities

An external driver can request individual terms of a nuclear derivative. Use the same geometry,
basis, atom order, grid, spin convention and Hamiltonian for every single point. For example, add
this section under `DFT` in an `ENERGY` calculation with nonperiodic GPW or GAPW and no `KPOINTS`
section.

```text
&AO_RESPONSE
  TASK EXPORT
  OUTPUT_FILE_NAME reference.dat
&END AO_RESPONSE
```

All files use whitespace-separated text, atomic units, one-based indices and Fortran array order.
Each matrix starts on a new line. With n basis functions and s spin channels, an AO matrix has n by
n real entries. Output files must be new. Use only complete files from successful runs.

- `EXPORT` writes `CP2K_AO_V1 n s natoms`, the AO count per atom, the overlap S and then Fock F and
  density P for each spin. This is the SCF reference before the active-space calculation.
- For `FOCK`, omit `ACTIVE_SPACE` and set `INPUT_FILE_NAME` to a file starting with
  `CP2K_DENSITY_V1 n s m`. Supply m sets of s full symmetric P matrices. The output starts with
  `CP2K_FOCK_V1 n s m` followed by the corresponding F matrices in the same order. For Hartree–Fock,
  F[P + Z] − F[P] gives the action of the two-electron kernel on a density direction Z.
- For `FORCE`, use `ENERGY_FORCE`, m = 1 and append s energy-weighted density matrices W for the
  overlap term. Read the force contribution with the usual `FORCE_EVAL / PRINT / FORCES` key. The
  supplied densities replace the SCF solution. These probes are nonstationary. The driver must solve
  the response equations and combine the terms with the active-space derivative before interpreting
  a gradient.

For a manual active space with Coulomb `FULL_GPW` integrals on one MPI rank, `GRID_FILE_NAME` adds a
second file during `EXPORT`. Its header is `CP2K_GRID_V1 ng s nactive n dvol` with ng grid points
and volume element dvol. Read n coefficients per active orbital for each spin, then four arrays of
length ng per AO (value and Cartesian derivatives in x, y, z order). Each retained pair starts with
its spin and two active indices, followed by ng Coulomb potential values before volume scaling. The
last line is `END`. Check integral screening and grid convergence before differentiating. The dense
matrices are replicated per rank. Grid output scales with ng times the number of AOs and retained
pairs.

### Projected embedding fields

For density functional embedding with a fixed cell, an external optimizer can represent an
electronic potential as a sum of cosines. Set `AO_RESPONSE / FIELD_FILE_NAME` and enable
`DFT / EXTERNAL_POTENTIAL` with `FUNCTION 0*X` to reserve the external potential for this field. Use
spin-paired molecular GPW, semilocal XC with `2ND_DERIV_ANALYTICAL T` and no `ACTIVE_SPACE`. Hybrid
and kinetic-energy-density response are excluded.

The first line is `CP2K_FIELD_V1 nmode m`. Each mode has a nonzero integer reciprocal lattice triple
**q** and a phase in radians. Follow the modes with the reference vector and m probe vectors of
nmode coefficients in hartree. Start each vector on a new line. A coefficient c contributes c cos(2π
**q** · **s** + phase) to the electron potential at fractional grid coordinate **s** relative to the
global grid origin.

- `EXPORT` uses m = 0 and includes the reference field in the SCF.
- `FOCK` uses m ≥ 2. Supply the reference density as probe 1 and repeat the reference field for this
  probe. Subsequent Fock matrices use the linearized XC potential v_xc[ρ₀] + f_xc\[ρ₀\](ρ − ρ₀) and
  the corresponding field. The density and field counts must agree.
- `FORCE` uses m = 2. Supply the reference and the displaced density followed by a single W matrix.
  The force contraction uses probe 2.

These are response terms at fixed basis functions for the potential. The driver optimizes the
coefficients and assembles the adjoint gradient. This interface does not differentiate a moving
atom-centered auxiliary basis.

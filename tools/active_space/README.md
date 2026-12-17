# Active-space clients for CP2K

## Classical selected configuration interaction

Use `AS_SOLVER QISKIT` to select CP2K's external solver socket. Start CP2K and run this client in a
second terminal in the same run directory. The default method needs Python 3.10 or later, NumPy 2
and SciPy. It does not import Qiskit or PySCF.

```sh
python3 -m pip install 'numpy>=2' 'scipy>=1.13'
python3 "$CP2K_ROOT/tools/active_space/client-sci.py" --determinants 1024 --output state.npz
```

For a small example replace `AS_SOLVER FCI` with `AS_SOLVER QISKIT` in a copy of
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

With PySCF installed, `--pyscf` replaces the determinant budget and residual expansions with
`selected_ci_spin0.SCI`. Use `--coeff-cutoff` (default 0.005) and `--select-cutoff` (default
0.00005) for independent control of retention and selection. Its product space need not be spin
complete. Tighten the thresholds or use the adaptive solver if the spin check fails.

## Embedding results

Each new potential triggers a fresh solve. CP2K receives the active energy without the inactive
constant and the spin-summed one-particle matrix. The optional NPZ saves the latest potential and
integrals (`h1`, `eri`, chemists' convention), `inactive`, active `energy`, `rdm1`, spin blocks
`rdm1s`, spin-summed `rdm2`, `determinants`, `spin_square` and `projected_residual`. The last step
need not be converged. Check CP2K's embedding convergence.

Run `python3 -m unittest discover -s tools/active_space` from the source directory. Install PySCF
for independent full configuration interaction references.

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

Both clients accept `--spin-analysis` to print the local spin matrix, natural occupations and single
occupancies at each step. The NPZ also saves these quantities, the cumulant and the one-based center
labels. To analyze the last saved state after checking CP2K convergence, run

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

Use `client-fci.py` with PySCF for small reference problems on the same socket. It targets
restricted singlets by default. For example, `--nroots 2` computes two states but returns the
ground-state energy and density. Add `--state-avg` to return the arithmetic means of both energies
and density matrices. Root energies, spin squares and residuals are saved separately. Residuals
refer to individual eigenvectors, not an averaged wave function. An average over roots assumes that
the same set of states remains relevant throughout embedding. `--print-ci 0.001` prints
configurations above the coefficient threshold, in ascending orbital order with 0, u, d and 2
denoting empty, alpha, beta and doubly occupied orbitals.

Use `--uhf` for two spin channels. CP2K supplies the multiplicity, the two one-body operators, three
two-electron blocks and the alpha-beta overlap. The spin projection is fixed by the multiplicity.
Total spin need not be pure. The client returns separate densities. In the NPZ the first axis of
`h1`, `rdm1` and `rdm1s` is alpha, beta. For `eri` and `rdm2` it is alpha-alpha, alpha-beta,
beta-beta. Local spin analysis requires a common restricted basis.

For the embedding framework and earlier FCI and variational examples see
[Battaglia et al.](https://doi.org/10.1038/s41524-024-01477-2) and the associated
[Materials Cloud data](https://doi.org/10.24435/materialscloud:47-6g).

# Classical selected configuration interaction for CP2K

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

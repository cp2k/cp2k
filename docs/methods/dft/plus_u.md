# DFT+U

DFT+U adds an energy correction to a set of localized orbitals, such as the $3d$ orbitals of a
transition metal. This set of orbitals is called the *Hubbard subspace*. In Quickstep, you choose
how to project the electronic states onto this subspace and specify the interaction parameters for
each atomic kind.

```{contents} Table of Contents
---
depth: 2
local:
---
```

## Why use DFT+U?

Semilocal functionals such as PBE can spread an electron over several atoms even when it should
localize on one of them. This tendency, known as *delocalization error*, can lead to an
underestimated band gap, an incorrect magnetic state or a failure to localize charge at a defect. It
can be particularly important for partially filled $d$ and $f$ shells.

DFT+U counteracts this tendency by penalizing fractional occupations in the Hubbard subspace. In the
Dudarev formulation \[[](#Dudarev1998)\], the total energy is

$$
E_{\mathrm{DFT}+U} = E_{\mathrm{DFT}} +
\sum_{I,\sigma} \frac{U_{\mathrm{eff}}^I}{2}
\mathrm{Tr}\left[n^{I\sigma} - (n^{I\sigma})^2\right].
$$

Here $n^{I\sigma}$ is the occupation matrix obtained by projecting the spin-$\sigma$ density matrix
onto the selected orbitals of atom $I$. The effective interaction $U_{\mathrm{eff}} = U-J$ combines
the Hubbard interaction $U$ and Hund's exchange $J$.

Each eigenvalue $f$ of the occupation matrix contributes $U_{\mathrm{eff}} f(1-f)/2$ to the
correction. For positive $U_{\mathrm{eff}}$, this contribution vanishes for an empty or fully
occupied orbital and is largest at half occupation. Consider one spin-up electron and one corrected
orbital on each of two equivalent sites. If the electron is shared equally, both occupations are
$1/2$ and the total penalty is $U_{\mathrm{eff}}/4$. If it localizes on one site, the occupations
are 1 and 0 and the penalty vanishes.

During each self-consistent field (SCF) iteration, the derivative of the energy correction with
respect to $f$ gives an additional potential $U_{\mathrm{eff}}(1/2-f)$. It shifts mostly occupied
orbitals down in energy and mostly empty ones up. This can open a band gap when the states near the
band edges have substantial weight in the corrected subspace.

## How to choose U

The value of $U$ depends on how the surrounding electrons screen a local charge and on how you
define the Hubbard subspace \[[](#Cococcioni2005)\]. Even for the same element, different oxidation
states or coordination environments can require different values.

### Use a published value

Search the literature for the same material and crystal phase. Look for a similar local environment,
oxidation state and magnetic order, especially if the study involves defects or surfaces. Check the
exchange-correlation functional, basis set, pseudopotential and
[projection method](#choose-the-projection-method). Find out whether the authors report
$U_{\mathrm{eff}}$ or use separate $U$ and $J$ terms.

Do not transfer a value from another code directly into CP2K. For example, a plane-wave calculation
using projector augmented-wave (PAW) datasets and a Quickstep calculation using tensorial projectors
can assign different occupations to the same Ni $3d$ shell.

### Fit to reference data

You can fit $U_{\mathrm{eff}}$ to experimental data or the results of higher-level calculations.
Depending on the system and properties of interest, suitable reference quantities include band gaps,
ionization energies, lattice constants, magnetic moments and formation energies. You can also
compare several features of the electronic structure, such as band dispersion, orbital character and
the density of states, with those obtained using a hybrid functional.

A value fitted to one property may give a poor description of others. Whenever possible, consider
several reference quantities and choose a value that gives the best overall agreement for the
properties relevant to your study.

### Calculate U and J from linear response

[Minimum-tracking linear response (MTLR)](#minimum-tracking-linear-response-mtlr) determines $U$ and
$J$ from the response to local perturbations without fitting a target property. Use the same
functional, basis set, pseudopotentials and projectors in the response calculation and in the
calculation that uses the resulting parameters.

## Set up a DFT+U calculation

Take antiferromagnetic NiO as an example. Here we apply $U_{\mathrm{eff}}=4$ eV to the $3d$ orbitals
of every Ni atom.

In `&FORCE_EVAL / &DFT`, set [PLUS_U_METHOD](#CP2K_INPUT.FORCE_EVAL.DFT.PLUS_U_METHOD) once for all
corrected kinds. The excerpts below use PBE with `BASIS_SET_FILE_NAME BASIS_MOLOPT` and
`POTENTIAL_FILE_NAME GTH_POTENTIALS`.

```text
UKS T
MULTIPLICITY 1
PLUS_U_METHOD TENSORIAL
```

Label the two Ni sublattices `Ni_A` and `Ni_B` in `&COORD`. In `&FORCE_EVAL / &SUBSYS`, give each
label its own `&KIND` section. Both kinds describe nickel, but their initial spin polarizations have
opposite signs.

```text
&KIND Ni_A
  ELEMENT Ni
  BASIS_SET DZVP-MOLOPT-SR-GTH
  POTENTIAL GTH-PBE
  MAGNETIZATION 2
  &DFT_PLUS_U
    N 3
    L 2
    U_MINUS_J [eV] 4.0
  &END DFT_PLUS_U
&END KIND
&KIND Ni_B
  ELEMENT Ni
  BASIS_SET DZVP-MOLOPT-SR-GTH
  POTENTIAL GTH-PBE
  MAGNETIZATION -2
  &DFT_PLUS_U
    N 3
    L 2
    U_MINUS_J [eV] 4.0
  &END DFT_PLUS_U
&END KIND
```

- [&DFT_PLUS_U](#CP2K_INPUT.FORCE_EVAL.SUBSYS.KIND.DFT_PLUS_U) applies to every atom of that kind.
  Include it in both Ni kinds and omit it from `&KIND O`.
- `N 3` and `L 2` select the $3d$ shell for the tensorial projectors. `L` takes the values 0, 1, 2
  and 3 for $s$, $p$, $d$ and $f$ orbitals, respectively.
- Enter $U_{\mathrm{eff}}$ as [U_MINUS_J](#CP2K_INPUT.FORCE_EVAL.SUBSYS.KIND.DFT_PLUS_U.U_MINUS_J)
  (alias `U_EFF`) and leave [J](#CP2K_INPUT.FORCE_EVAL.SUBSYS.KIND.DFT_PLUS_U.J) at zero for the
  Dudarev correction. Both keywords default to zero and use hartree if you omit the unit.

With `LOWDIN` or `TENSORIAL`, you can also include an explicit Hund interaction that couples
opposite spins \[[](#Chai2024b)\]. For example, to use $U=4.8$ eV and $J=0.8$ eV, set the following
values in both Ni `&DFT_PLUS_U` sections.

```text
U_MINUS_J [eV] 4.0
J [eV] 0.8
```

This DFT+U+J calculation has the same $U_{\mathrm{eff}}$ as the example above, but the extra $J$
term changes the correction.

## Choose the projection method

The projection method determines which occupations enter the correction. Different projectors can
give different occupations for the same density, so a value of $U$ obtained with one method may be
unsuitable for another.

- `MULLIKEN` (the default) uses net atomic orbital and overlap populations.
- `MULLIKEN_CHARGES` uses Mulliken gross orbital populations.
- `LOWDIN` symmetrically orthogonalizes the basis functions before projecting the density.
- `TENSORIAL` uses atomic reference orbitals and the inverse of their overlap matrix within the
  subspace.

For example, `LOWDIN` with `L 2` includes all $d$ basis functions on the selected atom, even if the
basis contains several radial functions for each angular component. Specifying `N` does not separate
these functions. With `TENSORIAL`, `N` is the principal quantum number and `L` is the angular
momentum. The Ni example therefore uses five $3d$ projectors per atom.

## Check the electronic state

To print the projected occupations at every SCF step, add the following section inside
`&FORCE_EVAL / &DFT / &PRINT`.

```text
&PLUS_U ON
  &EACH
    QS_SCF 1
  &END EACH
&END PLUS_U
```

With [&PLUS_U](#CP2K_INPUT.FORCE_EVAL.DFT.PRINT.PLUS_U) enabled, look for the last
`DFT+U occupations` table for each kind and spin. The `Trace` column gives the number of electrons
of that spin in the selected subspace.

For example, a Gamma-point PBE calculation on a four-atom NiO cell gave the following output for the
first Ni atom.

```text
  DFT+U occupations of spin 1 for the atoms of atomic kind 1: Ni_A

    Atom   Shell       d-2     d-1      d0     d+1     d+2   Trace
       1       1     0.997   0.997   0.941   0.997   0.940   4.872
           Total     0.997   0.997   0.941   0.997   0.940   4.872
```

The spin-2 trace on the same atom was 4.068. The difference, $4.872 - 4.068 = 0.804$, is the spin
polarization of its $3d$ subspace in electrons. On `Ni_B` the traces were reversed, giving $-0.804$.
The opposite signs show that the two sublattices retained the intended antiferromagnetic order. The
magnitude depends on the projectors and calculation settings.

DFT+U can converge to different magnetic or orbital configurations. Try several initial
configurations and compare their energies and occupations using the same computational settings.

If SCF is unstable, [U_RAMPING](#CP2K_INPUT.FORCE_EVAL.SUBSYS.KIND.DFT_PLUS_U.U_RAMPING) can
increase a positive $U_\mathrm{eff}$ gradually. For example, `U_RAMPING [eV] 0.5` increases
$U_\mathrm{eff}$ by 0.5 eV per step whenever the SCF convergence measure falls below
[EPS_U_RAMPING](#CP2K_INPUT.FORCE_EVAL.SUBSYS.KIND.DFT_PLUS_U.EPS_U_RAMPING). Make sure the
calculation reached the requested interaction strength before comparing energies.

## Minimum-tracking linear response (MTLR)

Minimum-tracking linear response (MTLR) determines the Hubbard $U$ and Hund's $J$ for a chosen
subspace from a series of SCF calculations. It is available for `LOWDIN` and `TENSORIAL` projectors
at the Gamma point only.

### How it works

CP2K applies a small local potential to the selected orbitals of one atom at a time. For each
perturbation it relaxes the electronic density at fixed geometry and measures the occupation
$n_\sigma$ and the subspace-averaged Hartree and exchange-correlation potential $v_\sigma$ for each
spin. Tracking these self-consistent solutions gives the response of the interacting system
\[[](#Moynihan2017), [](#Chai2024b)\].

For a perturbation strength $\alpha$, CP2K shifts the two spin channels by $0.9\alpha$ and
$1.1\alpha$. This changes both the total occupation and the spin polarization. With
$n_\pm = n_\uparrow \pm n_\downarrow$ and $v_\pm = v_\uparrow \pm v_\downarrow$, CP2K fits two
straight lines. Their slopes give

$$
U = \frac{1}{2}\frac{d v_+}{d n_+}, \qquad
J = -\frac{1}{2}\frac{d v_-}{d n_-}.
$$

Within one outer iteration, CP2K holds the current $U$ and $J$ fixed while it fits each target. It
then updates all selected kinds together and repeats the calculation.

### Set up a calculation

To perform an MTLR calculation, set [RUN_TYPE](#CP2K_INPUT.GLOBAL.RUN_TYPE) to `MTLR` in `&GLOBAL`.
The following input excerpts show how to determine $U$ and $J$ for the $1s$ orbitals of the hydrogen
molecular ion $\mathrm{H}_2^+$.

In `&FORCE_EVAL / &DFT`, choose the projection method and tell CP2K which atom to perturb.

```text
CHARGE +1
MULTIPLICITY 2
UKS T
PLUS_U_METHOD TENSORIAL
&MTLR
  EPS_U_J [eV] 0.01
  MAX_ITER 20
  &TARGET
    ATOM 1
  &END TARGET
&END MTLR
```

The ion has one electron, hence `CHARGE +1` and `MULTIPLICITY 2`. For your own system, use the
appropriate charge and multiplicity. Enable [UKS](#CP2K_INPUT.FORCE_EVAL.DFT.UKS) even for a singlet
(`MULTIPLICITY 1`) because determining $J$ requires the two spin channels to respond independently
to the perturbation.

Both atoms belong to `&KIND H`, so perturbing atom 1 gives one pair of parameters for both atoms. In
`&FORCE_EVAL / &SUBSYS / &KIND H`, specify the orbital shell and the starting values.

```text
&DFT_PLUS_U
  N 1
  L 0
  U_MINUS_J [eV] 5.0
  J [eV] 0.001
  &ATOMIC_PROJECTOR_TENSORIAL
    SHELL_CHARGE 0.1 0.0 0.0 0.0
  &END ATOMIC_PROJECTOR_TENSORIAL
&END DFT_PLUS_U
```

Here `N 1` and `L 0` select the $1s$ orbital. The optional `&ATOMIC_PROJECTOR_TENSORIAL` section
removes 0.1 electrons from the $s$ shell of the reference atom used to build the projector. This
changes the projector without changing the charge of the molecule.

The initial $U$ is $5.0 + 0.001 = 5.001$ eV. A starting point close to the expected solution can
save outer iterations. If several magnetic or orbital configurations are plausible, check whether
different starting values lead to the same electronic state.

#### Select representative atoms

[ATOM](#CP2K_INPUT.FORCE_EVAL.DFT.MTLR.TARGET.ATOM) uses global atom indices starting at 1 in the
full simulation cell. Each selected kind must have an active
[&DFT_PLUS_U](#CP2K_INPUT.FORCE_EVAL.SUBSYS.KIND.DFT_PLUS_U) section. All atoms of a kind share one
pair of parameters, so select at most one representative per kind across all `&TARGET` sections.
Assign inequivalent sites to separate kinds if they need different parameters.

In a larger system, use `ATOM 9 13` to perturb two atoms of different kinds independently with the
same list of strengths. To use different strengths, repeat `&TARGET` inside
[&MTLR](#CP2K_INPUT.FORCE_EVAL.DFT.MTLR).

```text
&TARGET
  ATOM 9
&END TARGET
&TARGET
  ATOM 13
  PERTURBATION_STRENGTH [eV] -0.10 -0.05 0.00 0.05 0.10
&END TARGET
```

#### Control the iterations

- [PERTURBATION_STRENGTH](#CP2K_INPUT.FORCE_EVAL.DFT.MTLR.TARGET.PERTURBATION_STRENGTH) accepts 3 to
  9 values. The default is $-0.2, -0.1, 0, 0.1, 0.2$ eV. Specify `[eV]` explicitly when entering
  values in eV. The input unit for a bare list is hartree.
- [REFERENCE_SCF](#CP2K_INPUT.FORCE_EVAL.DFT.MTLR.REFERENCE_SCF) defaults to `ON`. Each outer
  iteration starts with one unperturbed SCF calculation. Its orbitals initialize every perturbation,
  including the zero-strength point. This gives six SCF calculations per iteration for a single
  target with the default five strengths. [SCF_GUESS](#CP2K_INPUT.FORCE_EVAL.DFT.SCF.SCF_GUESS) must
  be `ATOMIC` or `RESTART`. With `ATOMIC`, setting `REFERENCE_SCF OFF` starts each perturbation from
  the atomic guess. `RESTART` requires the reference calculation.
- [EPS_U_J](#CP2K_INPUT.FORCE_EVAL.DFT.MTLR.EPS_U_J) defaults to 0.1 eV. The changes in both $U$ and
  $J$ must fall below this threshold for every target.
- [MAX_ITER](#CP2K_INPUT.FORCE_EVAL.DFT.MTLR.MAX_ITER) limits the number of outer iterations to 10
  by default. Set it to 1 for a single update.

The example uses a tighter threshold of 0.01 eV and allows up to 20 iterations. After the last
update, CP2K performs a final unperturbed SCF calculation with the latest parameters.

```{note}
Using the same reference wavefunction for all perturbations can improve SCF convergence and help
maintain a consistent electronic state across perturbations. For systems with competing magnetic or
orbital configurations, however, different initial guesses may lead to different self-consistent
solutions. In such cases, consider comparing the results with `REFERENCE_SCF OFF` and checking the
electronic state of each perturbed calculation.
```

### Check and use the results

Each `SCF run converged` message refers to a single electronic calculation. To check whether the
outer $U$ and $J$ iterations have converged, look for the `MTLR|` summary near the end of the
output. For example, a calculation on $\mathrm{H}_2^+$ gave the following results.

```text
MTLR| U and J converged after 2 iterations.
MTLR| Maximum change over U and J:   2.22130388E-03 eV
MTLR| Final parameters for KIND 1:
MTLR| Calculated Hubbard U:            6.63501628 eV
MTLR| Calculated Hund J:               1.92482985 eV
MTLR| Recommended CP2K input parameters:
MTLR|   U_MINUS_J [eV]                 4.71018643
MTLR|   J         [eV]                 1.92482985
```

Between the first and second iterations, the larger of the two changes was 0.00222 eV, below the
`EPS_U_J` setting (0.01 eV). If you see `U and J did not converge`, CP2K has reached `MAX_ITER` and
still prints the last estimates.

Before using the parameters, check the following.

1. Make sure every [SCF calculation](convergence.md) converged. Tighten `EPS_SCF` if the response is
   noisy.
1. Inspect the `Linear-regression data` tables. Plot `vhxc(+)` against `trq(+)` for $U$ and
   `vhxc(-)` against `trq(-)` for $J$. Each set of points should follow a straight line. If the
   occupations barely change or the points show jumps or curvature, vary the perturbation range and
   check that the slopes are stable and the electronic state stays consistent.
1. In periodic systems, the local perturbation repeats in every cell. Increase the supercell size
   until interactions between periodic images have a negligible effect on $U$ and $J$.

For a subsequent DFT+U+J calculation, copy the two lines under `Recommended CP2K input parameters`
into the corresponding `&DFT_PLUS_U` section, replacing the starting values. Keep the same
projectors, remove `&MTLR` and change `RUN_TYPE` to the desired calculation, for example `ENERGY`.
The printed `U_MINUS_J` already includes the subtraction of $J$.

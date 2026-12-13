# Basis Sets

In CP2K's {term}`Quickstep` module, the Kohn-Sham orbitals are expanded in atom-centered
[Gaussian type orbitals](https://en.wikipedia.org/wiki/Gaussian_orbital) as basis functions. Every
basis function has the following form:

$$\varphi_i(\vec r) =  R_i(r) \cdot Y_{l_i, m_i}(\theta, \phi)$$

Where $R(r)$ denotes the radial part and $Y_{lm}(\theta, \phi)$
[spherical harmonics](https://en.wikipedia.org/wiki/Spherical_harmonics) for the angular part. From
a physical point of view the best choice for the radial part would be
[Slater-type orbitals](https://en.wikipedia.org/wiki/Slater-type_orbital). However, CP2K uses
contracted Gaussians instead, because they have nicer analytic properties. Contracted Gaussians are
simply a weighted sum of primitive Gaussians with different exponents:

$$R_i(r) = r^{l_i} \sum_{j=1}^N c_{ij}\cdot \exp(-\alpha_j\cdot r^2)$$

The usage of atom-centered Gaussian basis sets also makes CP2K different from pure plane-wave codes:
increasing the real-space grid [CUTOFF](#CP2K_INPUT.FORCE_EVAL.DFT.MGRID.CUTOFF) improves the
auxiliary plane-wave representation of densities and potentials, but it does not by itself reach the
complete basis set limit. For systematic convergence, the Gaussian basis quality and the grid
parameters have to be considered together.

## Input Example

Basis sets are selected for each atomic [KIND](#CP2K_INPUT.FORCE_EVAL.SUBSYS.KIND). The files that
contain the basis definitions are listed in
[BASIS_SET_FILE_NAME](#CP2K_INPUT.FORCE_EVAL.DFT.BASIS_SET_FILE_NAME). CP2K searches these files in
the current directory and in the configured CP2K data directory.

```text
&FORCE_EVAL
  &DFT
    BASIS_SET_FILE_NAME BASIS_MOLOPT
  &END DFT
  &SUBSYS
    &KIND O
      BASIS_SET DZVP-MOLOPT-GTH
    &END KIND
    &KIND H
      BASIS_SET DZVP-MOLOPT-GTH
    &END KIND
  &END SUBSYS
&END FORCE_EVAL
```

## Basis Set Names

Many CP2K basis sets encode their purpose in the name:

- `SZV`, `DZVP`, `TZVP`, `TZV2P`, and `QZVPP` indicate increasing basis quality.
- `MOLOPT` basis sets are molecularly optimized Gaussian basis sets commonly used with GPW.
- `SR` indicates short-range MOLOPT variants. They are less diffuse and often more efficient for
  large condensed-phase systems when the target property does not require diffuse functions.
- `GTH` basis sets are intended for GTH pseudopotential calculations.
- `q1`, `q4`, `q6`, and similar suffixes indicate the number of valence electrons represented by the
  matching pseudopotential.
- `ae` basis sets are all-electron basis sets, commonly used with the GAPW method and
  `POTENTIAL ALL`.

For production calculations, use basis sets and pseudopotentials that were designed to work
together. For example, `DZVP-MOLOPT-GTH` for oxygen is normally paired with `GTH-PBE-q6` in a PBE
calculation, while UZH protocol basis sets from `BASIS_MOLOPT_UZH` are paired with corresponding
entries from `POTENTIAL_UZH`. For new GPW production inputs, these UZH protocol pairs are the
preferred starting point where available; the older MOLOPT/GTH libraries remain useful for
compatibility and comparison with established inputs. The same `BASIS_MOLOPT_UZH` file also contains
all-electron MOLOPT basis sets for GAPW simulations, such as `SVP-MOLOPT-GGA-ae`,
`TZVPP-MOLOPT-GGA-ae`, and `QZVPP-MOLOPT-GGA-ae`, to be used with `POTENTIAL ALL`.

## Basis Set Roles

The keyword [BASIS_SET](#CP2K_INPUT.FORCE_EVAL.SUBSYS.KIND.BASIS_SET) can carry an optional basis
type. Without an explicit type, CP2K uses the primary orbital basis:

```text
&KIND O
  BASIS_SET ORB DZVP-MOLOPT-GTH
&END KIND
```

This is equivalent to the more common short form:

```text
&KIND O
  BASIS_SET DZVP-MOLOPT-GTH
&END KIND
```

Other basis roles are used by specific methods, for example:

- `AUX_FIT` for the auxiliary density matrix method.
- `RI_AUX` for resolution-of-the-identity correlation methods.
- `LRI` for local resolution-of-the-identity approaches.

The method-specific documentation usually states which auxiliary basis is required.

## Convergence and Practical Choices

Start with a basis set that is appropriate for the target accuracy, then converge the grid
parameters. For many routine condensed-phase GPW calculations, double-zeta or triple-zeta MOLOPT
basis sets are common starting points. For new setups, first check whether a matching UZH protocol
basis and pseudopotential pair is available. Accurate energy differences, weak interactions,
response properties, and post-Hartree-Fock methods may require larger or more specialized basis
sets.

Diffuse basis functions can improve accuracy for molecular anions, excited states, polarizabilities,
and weak interactions, but they also increase the cost and may make the overlap matrix more
ill-conditioned. In periodic calculations, diffuse functions can also increase the number of
periodic images that have to be considered.

For a simple tested example, see [](../../getting-started/first-calculation).

## File format

We explain the file-format using the following example from the file `cp2k/data/BASIS_SET`:

```{code-block} text
---
lineno-start: 1
---
# Silicon
#
# Z(nuc) = 14
# Z(eff) = 4
# E(ref) = -3.739451 a.u. (DZV)
#
Si DZVP-GTH-PBE
  2
  3  0  1  4  2  2
        1.1815290892   0.3214648125   0.0000000000   0.0458533253   0.0000000000
        0.4454622072  -0.2454343061   0.0000000000  -0.2633419994   0.0000000000
        0.1674585747  -0.7952663455   0.0000000000  -0.5433222352   0.0000000000
        0.0564288769  -0.1828967955   1.0000000000  -0.3560783416   1.0000000000
  3  2  2  1  1
        0.4500000000   1.0000000000
```

**Lines 1-6** are comments, because they start with `#`.

**Line 7** specifies the element of the basis set (here: silicon) and the name of the basis-set
(here: 'DZVP-GTH-PBE').

**Line 8** specifies the number of sets this basis set contains (here: 2).

**Line 9** specifies the composition of the first set.

- The first number specifies the *principal quantum number* (here: 3). Since this basis-set is meant
  to be used with pseudo-potentials, it does not contain the core electrons. CP2K ignores this
  number. It is merely present for compatibility reasons and documentation.
- The second number specifies the minimal angular quantum number $l_\text{min}$ (here: 0).
- The third number specifies the maximal angular quantum number $l_\text{max}$ (here: 1).
- The fourth number specifies the number of exponents $N$ (here: 4).

The following numbers specify the number of contracted basis functions for each angular momentum
value $n_l$.

- The fifth number specifies the number of contractions for $l=0$ or s-functions (here: 2).
- The sixth number specifies the number of contractions for $l=1$ or p-functions (here: 2).

**Line 10-13** specify the coefficients of the first set. Each line consists of an exponent
$\alpha_j$, followed by contraction coefficients $c_{ij}$. For example, line 10 starts with the
exponent (1.181), followed by the two contraction coefficients for s-functions (0.321 and 0.0),
followed by the two contraction coefficients for p-functions (0.046 and 0.0).

The entire set consists of $\sum_{l=l_\text{min}}^{l_\text{max}} n_l \cdot (l+1)$ basis functions.
Each basis function consists of $N$ terms - one for every exponent.

The entire first set consists of the following 8 basis functions:

$$
\varphi_1(\vec r) &=  Y_{0,\ 0}\left [0.321 \cdot e^{-1.181r^2}  -0.245 \cdot e^{-0.445r^2} -0.795 \cdot e^{-0.164r^2} - 0.182 \cdot e^{-0.056 r^2} \right ] \\
\varphi_2(\vec r) &=  Y_{0,0} \cdot e^{-0.056 r^2} \\
\varphi_3(\vec r) &=  Y_{1,-1}\cdot r \left [0.046 \cdot e^{-1.181r^2}  -0.263 \cdot e^{-0.445r^2} -0.543 \cdot e^{-0.164r^2} - 0.356 \cdot e^{-0.056 r^2} \right ] \\
\varphi_4(\vec r) &=  Y_{1,0}\cdot r \left [0.046 \cdot e^{-1.181r^2}  -0.263 \cdot e^{-0.445r^2} -0.543 \cdot e^{-0.164r^2} - 0.356 \cdot e^{-0.056 r^2} \right ] \\
\varphi_5(\vec r) &=  Y_{1, +1}\cdot r \left [0.046 \cdot e^{-1.181r^2}  -0.263 \cdot e^{-0.445r^2} -0.543 \cdot e^{-0.164r^2} - 0.356 \cdot e^{-0.056 r^2} \right ] \\
\varphi_6(\vec r) &=  Y_{1,-1} \cdot r \cdot e^{-0.056 r^2} \\
\varphi_7(\vec r) &=  Y_{1,0} \cdot r \cdot e^{-0.056 r^2}  \\
\varphi_8(\vec r) &=  Y_{1, +1} \cdot r \cdot e^{-0.056 r^2}
$$

**Line 14** specifies the composition of the second set.

**Line 15** specify the coefficients of the second set.

The second set contributes the following 5 basis functions:

$$
\varphi_9(\vec r) &=  Y_{2,-2} \cdot r^2 \cdot e^{-0.45 r^2}  \\
\varphi_{10}(\vec r) &=  Y_{2,-1} \cdot r^2 \cdot e^{-0.45 r^2}  \\
\varphi_{11}(\vec r) &=  Y_{2,0} \cdot r^2 \cdot e^{-0.45 r^2}  \\
\varphi_{12}(\vec r) &=  Y_{2, +1} \cdot r^2 \cdot e^{-0.45 r^2}  \\
\varphi_{13}(\vec r) &=  Y_{2, +2} \cdot r^2 \cdot e^{-0.45 r^2} 
$$

## External tools

### Basis Set Exchange

This project is a library containing basis sets for use in quantum chemistry calculations. In
addition, this library has functionality for manipulation of basis set data.

The goal of this project is to create a consistent, thoroughly curated database of basis sets, and
to provide a standard nomenclature for quantum chemistry.

- Website: <https://www.basissetexchange.org>
- Source code: <https://github.com/MolSSI-BSE/basis_set_exchange>

### cp2k-basis: Browse Basis-sets and Pseudos

A library to parse CP2K basis sets and GTH pseudopotentials, which also comes with a webserver to
find out and select a basis set and its matching pseudopotential for your CP2K calculations.

- Live version: <https://cp2k-basis.pierrebeaujean.net/>
- Documentation: <https://pierre-24.github.io/cp2k-basis/>
- Source code: <https://github.com/pierre-24/cp2k-basis>

## See Also

- [](#VandeVondele2007)
- [](#Iannuzzi2026)
- [](#Mirhosseini2026)

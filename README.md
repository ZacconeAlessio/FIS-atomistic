# FIS-Atomistic

A small, transparent Python tool for computing the **local inversion-symmetry order parameter**
\(F_{\mathrm{IS}}\) from atomistic structures.

The implementation is inspired by the affine-force-field construction of:

> R. Milkus and A. Zaccone, *Local inversion-symmetry breaking controls the boson peak in glasses and crystals*, **Physical Review B 93, 094204 (2016)**.  
> https://doi.org/10.1103/PhysRevB.93.094204

## What is it for?

The code measures how strongly the bond contributions around each atom fail to cancel under a prescribed shear/strain channel.

For atom \(i\), the affine-force field for the strain channel \((\mu,\nu)\) is

$$
\boldsymbol{\Xi}_i^{\mu\nu}
=
\sum_j
w_{ij}\,
\mathbf{n}_{ij}\,
n_{ij}^{\mu} n_{ij}^{\nu},
$$

with normalization

$$
D_i^{\mu\nu}
=
\sum_j
w_{ij}^{\,2}
\left(
n_{ij}^{\mu} n_{ij}^{\nu}
\right)^2,
$$

and the local inversion-symmetry parameter is

$$
F_{\mathrm{IS},i}^{\mu\nu}
=
1-
\frac{
\left|\boldsymbol{\Xi}_i^{\mu\nu}\right|^2
}{
D_i^{\mu\nu}
}.
$$

The same **directed neighbor sum** is used in the numerator and denominator.

For a perfectly inversion-symmetric local environment, the bond contributions cancel pairwise,

$$
\boldsymbol{\Xi}_i^{\mu\nu}=0,
$$

and therefore

$$
F_{\mathrm{IS},i}^{\mu\nu}=1,
$$

provided that \(D_i^{\mu\nu}\neq 0\).

It is also useful to define the complementary affine-force-imbalance measure

$$
S_i^{\mu\nu}
\equiv
1-F_{\mathrm{IS},i}^{\mu\nu}
=
\frac{
\left|\boldsymbol{\Xi}_i^{\mu\nu}\right|^2
}{
D_i^{\mu\nu}
}.
$$

Larger \(S_i\) corresponds to stronger local inversion-symmetry breaking and a larger local affine-force imbalance.
## What should \(F_{\mathrm{IS}}\) be interpreted as?

The intended use is as a **structural proxy** for local environments that may be more susceptible to:

- non-affine elastic response;
- local mechanical softening;
- low-frequency / quasi-localized vibrations;
- rearrangements or plastic activity;
- structural contributions associated with excess low-frequency vibrational states / the Boson peak.

However, **do not interpret \(F_{\mathrm{IS}}\) as a direct soft-mode detector or a universal machine-learning softness parameter**.

For a new material, the recommended practice is to validate the structural proxy against one or more independent quantities such as:

- \(D^2_{\min}\) during deformation;
- local non-affine displacement;
- local shear modulus;
- participation in low-frequency Hessian eigenmodes;
- local Debye-Waller factor;
- propensity for rearrangement;
- vibrational density of states or mode-resolved participation.

The physical meaning of a numerical value depends on the **neighbor network, chemical species, bond weights, dimensionality, and strain channel**.

## Important: \(F_{\mathrm{IS}}\) is not restricted to [0,1]

Negative values are mathematically possible and are not automatically a coding error.

The numerator is the square of a vector sum and therefore contains bond-bond cross terms, whereas the denominator contains the sum of the individual squared contributions.

A useful sanity check is a regular tetrahedral first shell: in the equal-bond-length limit,

\[
F_{\mathrm{IS}}=-\frac{1}{3}
\]

for each of the `xy`, `xz`, and `yz` shear channels.

This is included in the built-in self-test.

## Installation

Python 3.9+ is recommended.

Clone the repository and install:

```bash
pip install -r requirements.txt
```

or install the minimal packages manually:

```bash
pip install numpy ase matplotlib
```

`numpy` is required.

`ase` is strongly recommended because it provides robust reading of many atomistic formats and scalable periodic neighbor lists.

`matplotlib` is needed only for `--plot`.

## Supported structures

With ASE installed, the code can read formats supported by `ase.io`, including common:

- CIF
- VASP POSCAR / CONTCAR
- XYZ / extended XYZ
- LAMMPS-related formats
- ASE trajectories
- many other atomistic formats

Without ASE, a minimal XYZ/extXYZ fallback is available.

## Quick sanity check

Run:

```bash
python fis_atomistic.py --self-test
```

Expected output includes approximately:

```text
Self-test A: inversion-paired shell (expected F_IS = 1)
  xy: 1
  xz: 1
  yz: 1

Self-test B: regular tetrahedron (expected F_IS = -1/3)
  xy: -0.333333333333
  xz: -0.333333333333
  yz: -0.333333333333

All self-tests passed.
```

## Basic usage

### 1. Bulk material with a uniform cutoff

```bash
python fis_atomistic.py structure.xyz \
    --cutoff 3.0 \
    --pbc xyz \
    --weight distance \
    --output results \
    --plot
```

### 2. Pair-specific neighbor network

Example: Si-centered Si-O tetrahedra only:

```bash
python fis_atomistic.py silica.cif \
    --pair-cutoffs '{"Si-O":2.2}' \
    --central Si \
    --neighbors O \
    --pbc xyz \
    --weight distance \
    --output silica_FIS \
    --plot
```

This computes \(F_{\mathrm{IS}}\) only on Si atoms using O neighbors inside 2.2 Å.

### 3. Slab

For a slab with vacuum along \(z\):

```bash
python fis_atomistic.py slab.cif \
    --cutoff 3.2 \
    --pbc xy \
    --channels xy,xz,yz \
    --weight distance \
    --output slab_FIS
```

Do **not** apply periodicity along the vacuum direction.

### 4. Pair-specific bond stiffnesses

If effective spring constants or force-constant weights are known:

```bash
python fis_atomistic.py structure.cif \
    --pair-cutoffs '{"A-B":2.5,"B-B":3.0}' \
    --pair-stiffness '{"A-B":1.0,"B-B":0.7}' \
    --weight stiffness-distance \
    --pbc xyz \
    --output weighted_FIS
```

The bond weight is then

\[
w_{ij}=\kappa_{ij}R_{ij}.
\]

## Choosing the weighting

The command-line option is:

```text
--weight direction
--weight distance
--weight stiffness-distance
```

### `direction`

\[
w_{ij}=1.
\]

Use this for the strict equal-\(\kappa\), equal-\(R_0\) geometric limit.

### `distance` — default

\[
w_{ij}=R_{ij}.
\]

Use this when bond lengths vary but all selected bonds are assumed to have the same effective stiffness.

### `stiffness-distance`

\[
w_{ij}=\kappa_{ij}R_{ij}.
\]

Use this when different bond types have known or intentionally assigned effective stiffnesses.

For chemically complex systems, this is the closest of the three options to the affine-force-field expression, provided the chosen \(\kappa_{ij}\) values are physically meaningful.

## Neighbor definition matters

The code deliberately does **not** guess a cutoff by default.

You must specify either:

```text
--cutoff RC
```

or pair-specific cutoffs:

```text
--pair-cutoffs '{"A-B":2.5,"B-B":3.0}'
```

This is intentional. Different neighbor definitions can change \(F_{\mathrm{IS}}\) substantially.

For publishable analysis:

1. identify the physically relevant first coordination shell;
2. inspect the radial distribution function / pair distribution;
3. choose cutoffs before comparing configurations;
4. keep those cutoffs fixed across the dataset;
5. report them explicitly.

Avoid tuning the cutoff separately for every structure.

## Directed neighbor sum

The implementation uses a **directed** local neighbor sum.

For each central atom \(i\), every neighbor \(j\) contributes to the affine-force vector of \(i\). The normalization is formed from exactly the same list of contributions.

This is essential: do not compute the numerator from directed local sums and normalize using a differently counted set of bonds.

## 3D aggregate

By default, a 3D calculation uses:

```text
xy, xz, yz
```

The aggregate is formed as

\[
F_{\mathrm{IS},i}^{\mathrm{shear3}}
=
1-
\frac{
N_i^{xy}+N_i^{xz}+N_i^{yz}
}{
D_i^{xy}+D_i^{xz}+D_i^{yz}
}.
\]

The code **does not** simply average \(F_{\mathrm{IS}}^{xy}\), \(F_{\mathrm{IS}}^{xz}\), and \(F_{\mathrm{IS}}^{yz}\).

This gives the channels with larger physically weighted denominators their appropriate statistical weight.

## Output files

For

```bash
--output sample
```

the code writes:

```text
sample.csv
sample.extxyz
sample_summary.txt
sample_hist.png       # only with --plot
```

### `sample.csv`

Contains, for every atom:

- atom index and species;
- Cartesian coordinates;
- coordination number;
- \(F_{\mathrm{IS}}\) for each requested shear channel;
- per-channel `softness = 1 - F_IS`;
- aggregate \(F_{\mathrm{IS}}\);
- aggregate softness;
- `softness_percentile`.

The percentile is useful for selecting the most affine-force-imbalanced atoms **within the same structure / analysis definition**.

### `sample.extxyz`

Contains:

- position;
- aggregate \(F_{\mathrm{IS}}\);
- aggregate softness;
- softness percentile.

It can be visualized in OVITO or other programs that read extended XYZ.

A useful visualization is to color atoms by `softness_percentile`, so the most strongly affine-force-imbalanced regions are easy to see.

## A recommended workflow for soft-region analysis

For a family of configurations:

1. choose a physically justified, fixed neighbor network;
2. choose `direction`, `distance`, or `stiffness-distance`;
3. calculate local \(F_{\mathrm{IS},i}\) / \(S_i=1-F_{\mathrm{IS},i}\);
4. map the values spatially;
5. define candidate soft regions using a percentile threshold, e.g. top 5–10% in \(S_i\);
6. independently measure rearrangements, \(D^2_{\min}\), local modulus, or low-frequency mode participation;
7. test whether the high-\(S_i\) atoms are statistically enriched in those independent soft/rearranging populations.

For time-dependent simulations, it is especially informative to ask whether \(F_{\mathrm{IS}}\) at time \(t\) predicts rearrangement at a later time \(t+\Delta t\).

## Boson-peak / vibrational analysis

The Milkus-Zaccone framework links local inversion-symmetry breaking to non-affine lattice dynamics and excess low-frequency vibrational response.

For atomistic simulations, a useful test is:

1. compute the Hessian / dynamical matrix;
2. obtain low-frequency eigenmodes;
3. calculate a per-atom low-frequency participation measure, for example

\[
P_i(\omega<\omega_c)
=
\sum_{\omega_k<\omega_c}
|\mathbf e_{ik}|^2;
\]

4. correlate \(P_i\) with local \(S_i=1-F_{\mathrm{IS},i}\).

A positive correlation would support using affine-force imbalance as a structural proxy for soft vibrational regions in that material.

The code does **not** compute the Hessian or vibrational density of states itself.

## Caveats

### 1. Chemical networks

In multicomponent systems, do not blindly include every atom inside one radial cutoff.

Define the mechanically meaningful pair network explicitly.

### 2. Surfaces

For slabs, treat the vacuum direction as nonperiodic.

Surface atoms have reduced coordination by construction, so compare like with like:

- surface vs surface;
- bulk-like vs bulk-like;
- clean vs adsorbed using the same neighbor rules.

### 3. Crystals need not have \(F_{\mathrm{IS}}=1\)

A crystal can be globally ordered while its local coordination shell is not inversion symmetric.

Tetrahedral crystals are an important example.

Therefore \(F_{\mathrm{IS}}\) is **not a generic crystallinity parameter**.

### 4. Negative values

Negative \(F_{\mathrm{IS}}\) values can be physically meaningful consequences of the normalization and local geometry.

Do not clip them to zero.

### 5. Fixed cutoffs

If a hard cutoff lies directly on a fluctuating neighbor shell, tiny displacements can change coordination discontinuously.

Choose cutoffs in minima of pair-distribution functions whenever possible.

## Citation

If you use the conceptual basis of this order parameter, please cite:

```bibtex
@article{MilkusZaccone2016,
  author  = {Milkus, Rico and Zaccone, Alessio},
  title   = {Local inversion-symmetry breaking controls the boson peak in glasses and crystals},
  journal = {Physical Review B},
  volume  = {93},
  pages   = {094204},
  year    = {2016},
  doi     = {10.1103/PhysRevB.93.094204}
}
```

If you publish results obtained with this repository, please also cite the repository release/DOI if one is assigned.

## License

Choose a license before making the repository public.

For an open scientific utility, MIT or BSD-3-Clause are common permissive choices. You can add a license directly from the GitHub web interface when creating the repository.

## Contributing

Issues, validation examples, additional readers, and comparisons against low-frequency modes or rearrangement metrics are welcome.

# FIS-Atomistic

A transparent Python tool for computing the **local inversion-symmetry order parameter**
$F_{\mathrm{IS}}$ from atomistic structures.

The implementation is inspired by the affine-force-field construction of:

> R. Milkus and A. Zaccone, *Local inversion-symmetry breaking controls the boson peak in glasses and crystals*, **Physical Review B 93, 094204 (2016)**.  
> https://doi.org/10.1103/PhysRevB.93.094204

---

## What is it for?

The code measures how strongly the bond contributions around each atom fail to cancel under a prescribed shear/strain channel.

For atom $i$, the affine-force field associated with the strain channel $(\mu,\nu)$ is

```math
\boldsymbol{\Xi}_i^{\mu\nu}
=
\sum_j
w_{ij}\,
\mathbf{n}_{ij}\,
n_{ij}^{\mu} n_{ij}^{\nu}.
```

The corresponding normalization is

```math
D_i^{\mu\nu}
=
\sum_j
w_{ij}^{\,2}
\left(
n_{ij}^{\mu} n_{ij}^{\nu}
\right)^2.
```

The local inversion-symmetry parameter is then

```math
F_{\mathrm{IS},i}^{\mu\nu}
=
1-
\frac{
\left|\boldsymbol{\Xi}_i^{\mu\nu}\right|^2
}{
D_i^{\mu\nu}
}.
```

The **same directed neighbor sum** is used in the numerator and denominator.

For a perfectly inversion-symmetric local environment, the bond contributions cancel pairwise,

```math
\boldsymbol{\Xi}_i^{\mu\nu}=0,
```

and therefore

```math
F_{\mathrm{IS},i}^{\mu\nu}=1,
```

provided that $D_i^{\mu\nu}\neq 0$.

It is also useful to define the complementary affine-force-imbalance quantity

```math
S_i^{\mu\nu}
\equiv
1-F_{\mathrm{IS},i}^{\mu\nu}
=
\frac{
\left|\boldsymbol{\Xi}_i^{\mu\nu}\right|^2
}{
D_i^{\mu\nu}
}.
```

Larger $S_i$ corresponds to stronger local affine-force imbalance.

---

## Physical interpretation

The intended use of this code is as a **structural proxy** for local environments that may be more susceptible to non-affine mechanical response.

In atomistic simulations, regions with stronger local inversion-symmetry breaking may be useful candidates for investigating correlations with:

- non-affine elastic response;
- local mechanical softening;
- low-frequency or quasi-localized vibrational modes;
- irreversible rearrangements or plastic activity;
- structural contributions associated with excess low-frequency vibrational states and the Boson peak.

However, $F_{\mathrm{IS}}$ should **not** be interpreted as a direct measurement of a soft mode, a local elastic modulus, a plastic event, or a universal machine-learning “softness” parameter.

For a new material, the recommended procedure is to validate $F_{\mathrm{IS}}$ against one or more independent quantities such as $D^2_{\min}$, non-affine displacement, local shear modulus, low-frequency Hessian eigenmodes, local Debye-Waller factors, or rearrangement propensity.

The numerical value of $F_{\mathrm{IS}}$ depends on the chosen neighbor network, chemical species, bond weights, dimensionality, and strain channel.

---

## Important: $F_{\mathrm{IS}}$ is not restricted to the interval $[0,1]$

Negative values are mathematically possible and are **not automatically a coding error**.

The numerator contains the square of a vector sum,

```math
\left|
\sum_j \mathbf{a}_j
\right|^2,
```

which contains cross terms between different bonds, whereas the denominator contains only the sum of the corresponding squared individual contributions.

A useful example is a perfect regular tetrahedral first shell. In the equal-bond-length limit, the present normalization gives

```math
F_{\mathrm{IS}}=-\frac{1}{3}
```

for each of the $xy$, $xz$, and $yz$ shear channels.

This analytic result is included in the built-in self-test.

Therefore, $F_{\mathrm{IS}}$ is **not a generic crystallinity parameter**: a perfectly ordered crystal may have a local coordination geometry that is not inversion symmetric.

---

## Installation

Python 3.9 or newer is recommended.

Clone the repository and install the dependencies:

```bash
pip install -r requirements.txt
```

or install them manually:

```bash
pip install numpy ase matplotlib
```

`numpy` is required.

`ase` is strongly recommended because it provides robust reading of many atomistic file formats and scalable periodic neighbor lists.

`matplotlib` is only required if the `--plot` option is used.

---

## Supported structure formats

With ASE installed, the code can read many formats supported by `ase.io`, including commonly used:

- CIF files;
- VASP POSCAR / CONTCAR files;
- XYZ and extended XYZ files;
- ASE trajectory files;
- many LAMMPS-related formats;
- other atomistic formats supported by ASE.

Without ASE, the script contains a minimal fallback reader for XYZ and extended XYZ files.

---

## Quick validation

Before analyzing any production structure, run the built-in analytic tests:

```bash
python fis_atomistic.py --self-test
```

The expected output is approximately:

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

These tests check two important limiting cases:

1. a local environment containing exact inversion-related bond pairs, for which $F_{\mathrm{IS}}=1$;
2. a regular tetrahedron, for which the present normalization gives $F_{\mathrm{IS}}=-1/3$.

---

## Basic usage

### Bulk system with a uniform cutoff

```bash
python fis_atomistic.py structure.xyz \
    --cutoff 3.0 \
    --pbc xyz \
    --weight distance \
    --output results \
    --plot
```

### Chemically selected local environment

For example, to analyze Si-centered Si-O coordination environments only:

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

This computes $F_{\mathrm{IS}}$ only for Si atoms, using O atoms inside 2.2 Å as neighbors.

### Slab geometry

For a slab with vacuum along the $z$ direction:

```bash
python fis_atomistic.py slab.cif \
    --cutoff 3.2 \
    --pbc xy \
    --channels xy,xz,yz \
    --weight distance \
    --output slab_FIS
```

Do **not** apply periodic boundary conditions along the vacuum direction.

### Pair-specific bond stiffnesses

If effective pair stiffnesses are known or intentionally assigned:

```bash
python fis_atomistic.py structure.cif \
    --pair-cutoffs '{"A-B":2.5,"B-B":3.0}' \
    --pair-stiffness '{"A-B":1.0,"B-B":0.7}' \
    --weight stiffness-distance \
    --pbc xyz \
    --output weighted_FIS
```

The bond contribution is then weighted by

```math
w_{ij}=\kappa_{ij}R_{ij}.
```

---

## Choice of bond weighting

The command-line options are:

```text
--weight direction
--weight distance
--weight stiffness-distance
```

### `direction`

```math
w_{ij}=1.
```

This is the equal-stiffness, equal-bond-length geometric limit.

### `distance`

```math
w_{ij}=R_{ij}.
```

This is the default.

Use it when the selected bonds have different lengths but are assumed to have the same effective stiffness.

### `stiffness-distance`

```math
w_{ij}=\kappa_{ij}R_{ij}.
```

Use this when different bond types have known or intentionally assigned effective stiffnesses.

For chemically complex systems, this is the closest of the three options to the affine-force-field expression when the chosen $\kappa_{ij}$ values have a clear physical meaning.

---

## Neighbor definition is crucial

The script deliberately does **not** guess a cutoff automatically.

You must provide either a uniform cutoff,

```text
--cutoff RC
```

or pair-specific cutoffs, for example

```text
--pair-cutoffs '{"A-B":2.5,"B-B":3.0}'
```

This is intentional because different neighbor definitions can change $F_{\mathrm{IS}}$ substantially.

For a publishable analysis, the recommended practice is:

1. identify the physically relevant coordination shell;
2. inspect the radial or pair-distribution functions;
3. choose the cutoff before comparing structures;
4. keep the same cutoff definition across the dataset;
5. report the cutoff values explicitly.

Avoid adjusting the cutoff independently for every configuration.

If a hard cutoff lies directly on a fluctuating neighbor shell, very small displacements can change the coordination discontinuously. Whenever possible, choose cutoffs near minima of the relevant pair-distribution functions.

---

## Directed neighbor convention

The implementation uses a **directed local neighbor sum**.

For each central atom $i$, every selected neighbor $j$ contributes to the local affine-force vector of $i$.

The denominator is constructed from exactly the same directed list of contributions.

This is important: the numerator must not use a directed local sum while the normalization uses a differently counted set of bonds.

---

## Three-dimensional shear aggregate

By default, a 3D calculation evaluates the three independent shear channels

```text
xy, xz, yz
```

separately.

The aggregate local quantity is formed at the numerator/denominator level:

```math
F_{\mathrm{IS},i}^{\mathrm{shear3}}
=
1-
\frac{
N_i^{xy}+N_i^{xz}+N_i^{yz}
}{
D_i^{xy}+D_i^{xz}+D_i^{yz}
}.
```

The code does **not** simply take an arithmetic average of
$F_{\mathrm{IS}}^{xy}$, $F_{\mathrm{IS}}^{xz}$, and $F_{\mathrm{IS}}^{yz}$.

This construction gives each shear channel the appropriate weight through its denominator.

---

## Global $F_{\mathrm{IS}}$

The global value reported by the code is not the simple arithmetic average of the local $F_{\mathrm{IS},i}$ values.

For one strain channel,

```math
F_{\mathrm{IS}}^{\mu\nu}
=
1-
\frac{
\sum_i
\left|
\boldsymbol{\Xi}_i^{\mu\nu}
\right|^2
}{
\sum_i
D_i^{\mu\nu}
}.
```

This preserves the normalization of the underlying affine-force expression.

The code also reports the mean and median of the local distribution separately, where appropriate.

---

## Output files

For

```bash
--output sample
```

the script writes:

```text
sample.csv
sample.extxyz
sample_summary.txt
sample_hist.png
```

The PNG file is produced only if `--plot` is specified.

### `sample.csv`

The CSV contains, for each atom:

- atom index;
- chemical species;
- Cartesian coordinates;
- coordination number;
- $F_{\mathrm{IS}}$ for every requested strain channel;
- `softness = 1 - F_IS` for every requested channel;
- aggregate $F_{\mathrm{IS}}$;
- aggregate affine-force-imbalance proxy;
- percentile rank of the aggregate proxy;
- numerator and denominator values used in the normalization.

### `sample.extxyz`

The extended XYZ file contains:

- atom positions;
- aggregate $F_{\mathrm{IS}}$;
- aggregate affine-force-imbalance proxy;
- percentile rank.

It can be opened in visualization packages such as OVITO.

A useful visualization is to color atoms by `softness_percentile`, so that the atoms with the strongest local affine-force imbalance are easily identified.

---

## Recommended workflow for identifying candidate soft regions

For a family of atomistic configurations:

1. choose a physically justified and fixed neighbor network;
2. choose the appropriate bond weighting;
3. compute local $F_{\mathrm{IS},i}$ and $S_i=1-F_{\mathrm{IS},i}$;
4. visualize the spatial distribution;
5. identify candidate soft regions, for example using the highest 5–10% of $S_i$ values;
6. independently determine actual rearrangements, $D^2_{\min}$, local modulus, or low-frequency mode participation;
7. test statistically whether high-$S_i$ atoms are enriched in those independently identified soft or rearranging populations.

For time-dependent simulations, a particularly useful test is whether $F_{\mathrm{IS}}$ at time $t$ predicts a rearrangement at a later time $t+\Delta t$.

That is a stronger test than correlating $F_{\mathrm{IS}}$ with a quantity measured after the rearrangement has already occurred.

---

## Connection to soft vibrational modes and the Boson peak

The physical motivation of the Milkus-Zaccone framework is the connection between local inversion-symmetry breaking, non-affine lattice dynamics, and excess low-frequency vibrational response.

A useful atomistic validation is therefore to compare local affine-force imbalance with low-frequency eigenmodes of the Hessian or dynamical matrix.

For example, define a local low-frequency participation measure

```math
P_i(\omega<\omega_c)
=
\sum_{\omega_k<\omega_c}
\left|
\mathbf e_{ik}
\right|^2,
```

where $\mathbf e_{ik}$ is the displacement amplitude of atom $i$ in eigenmode $k$.

One can then test the correlation between

```math
S_i=1-F_{\mathrm{IS},i}
```

and $P_i$.

A statistically significant positive correlation would support using local affine-force imbalance as a structural proxy for soft vibrational regions in that particular material.

The present code does **not** calculate the Hessian, vibrational density of states, or normal modes itself.

---

## Connection to non-affine rearrangements

The same idea can be tested under mechanical deformation.

For example, calculate $F_{\mathrm{IS},i}$ in the undeformed or weakly deformed structure and then compare it with a later non-affine displacement measure such as $D^2_{\min}$.

The key question is whether regions with larger

```math
S_i=1-F_{\mathrm{IS},i}
```

have an enhanced probability of subsequent non-affine rearrangement.

This predictive test is preferable to assuming that every low-$F_{\mathrm{IS}}$ atom is necessarily mechanically soft.

---

## Surfaces and interfaces

For slab calculations, periodicity should normally be applied only in the directions parallel to the surface.

For example, with vacuum along $z$:

```text
--pbc xy
```

Surface atoms naturally have reduced coordination relative to bulk atoms, so direct comparisons should be made consistently:

- surface atoms should be compared with surface atoms;
- bulk-like atoms should be compared with bulk-like atoms;
- clean and adsorbed structures should use exactly the same neighbor definition;
- the same pair cutoffs should be retained across the comparison.

When studying adsorption, it is often more meaningful to calculate $F_{\mathrm{IS}}$ on the substrate network and examine

```math
\Delta F_{\mathrm{IS},i}
=
F_{\mathrm{IS},i}^{\mathrm{adsorbed}}
-
F_{\mathrm{IS},i}^{\mathrm{clean}}
```

than to define the substrate atom's inversion symmetry using only the adsorbate atoms as neighbors.

---

## Multicomponent materials

For chemically complex systems, do not automatically include every atom inside one radial cutoff.

Instead, define the mechanically meaningful interaction network explicitly.

For example:

```bash
python fis_atomistic.py material.cif \
    --pair-cutoffs '{"A-B":2.4,"B-C":2.8}' \
    --central A,B \
    --neighbors B,C \
    --weight distance \
    --output material_FIS
```

If the mechanical response of different bond types is known to differ substantially, consider using `--weight stiffness-distance` with physically justified pair stiffnesses.

---

## Comparing different materials

Absolute values of $F_{\mathrm{IS}}$ should be compared cautiously across materials with different coordination geometries or different neighbor definitions.

For example:

- a centrosymmetric octahedral environment may naturally produce $F_{\mathrm{IS}}$ close to 1;
- a regular tetrahedral environment is not inversion symmetric and gives a very different reference value;
- a surface has reduced coordination compared with its bulk counterpart;
- multicomponent systems may require chemically specific neighbor networks.

For this reason, the most robust comparisons are often made:

- within the same material;
- using the same neighbor definition;
- using the same weighting;
- between different thermodynamic states, preparation protocols, strains, or local environments.

---

## Notes on interpretation

Higher $F_{\mathrm{IS}}$ means stronger cancellation of the selected affine-force contributions.

Lower $F_{\mathrm{IS}}$, or equivalently larger

```math
S_i=1-F_{\mathrm{IS},i},
```

means stronger local affine-force imbalance.

The repository uses the output name `softness_aggregate` for $S_i$ as a convenient analysis label. This should be interpreted as an **affine-force-imbalance proxy**, not as a statement that a universal microscopic softness has been established.

Users are encouraged to validate any proposed connection to plasticity, soft modes, local elastic constants, or dynamical heterogeneity for their own material.

---

## Citation

If you use this code or the local inversion-symmetry $F_{\mathrm{IS}}$ methodology in a publication, please cite:

> R. Milkus and A. Zaccone,  
> **Local inversion-symmetry breaking controls the boson peak in glasses and crystals**,  
> *Physical Review B* **93**, 094204 (2016).  
> DOI: https://doi.org/10.1103/PhysRevB.93.094204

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

This repository provides an atomistic implementation and extension of the local inversion-symmetry analysis described in the paper above.

## License

Please add an explicit software license before making the repository public.

For a small open scientific utility, common permissive choices include:

- MIT License;
- BSD 3-Clause License.

A license can be added directly through the GitHub web interface.

---

## Suggested repository structure

```text
FIS-Atomistic/
├── fis_atomistic.py
├── README.md
├── requirements.txt
├── LICENSE
├── .gitignore
└── examples/
```

A useful future `examples/` directory could contain:

```text
examples/
├── inversion_symmetric/
├── tetrahedron/
├── amorphous_glass/
└── slab/
```

The first two can serve as analytic validation cases, while the latter two can demonstrate realistic workflows.

---

## Contributing

Issues, pull requests, validation structures, new file-format examples, and comparisons against vibrational modes, non-affine displacements, or local mechanical observables are welcome.

If you discover a case in which the neighbor construction or normalization gives unexpected behavior, please include the structure file, the exact command used, and the selected pair cutoffs when opening an issue.

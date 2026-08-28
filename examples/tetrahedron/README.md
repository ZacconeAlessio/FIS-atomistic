# Regular-tetrahedron validation example

This structure contains one central Si atom and four O neighbors at the vertices of a regular tetrahedron.

Run from the repository root:

```bash
python fis_atomistic.py examples/tetrahedron/structure.xyz \
    --pair-cutoffs '{"Si-O":1.1}' \
    --central Si \
    --neighbors O \
    --pbc none \
    --weight direction \
    --output tetrahedron_test
```

For the central Si atom, the expected result is

```math
F_{\mathrm{IS}}^{xy}
=
F_{\mathrm{IS}}^{xz}
=
F_{\mathrm{IS}}^{yz}
=
F_{\mathrm{IS}}^{\mathrm{aggregate}}
=
-\frac{1}{3}.
```

This example demonstrates that negative values of the present normalized order parameter are mathematically legitimate and that a perfectly ordered tetrahedral environment is not locally inversion symmetric.

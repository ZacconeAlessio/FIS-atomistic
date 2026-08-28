# Inversion-paired validation example

This structure contains one central Si atom and eight O neighbors arranged as four exact inversion-related bond pairs.

Run from the repository root:

```bash
python fis_atomistic.py examples/inversion_pairs/structure.xyz \
    --pair-cutoffs '{"Si-O":1.1}' \
    --central Si \
    --neighbors O \
    --pbc none \
    --weight direction \
    --output inversion_test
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
1.
```

The result follows from exact pairwise cancellation of the affine-force contributions.

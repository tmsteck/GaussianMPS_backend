# Model Scope

## Current Target

The first supported target is a single-site, three-orbital `t2g + SOC`
impurity inspired by Sr2IrO4 / Ca2RuO4-style local physics.

The local spin-orbital basis is:

```text
1: yz up
2: yz down
3: zx up
4: zx down
5: xy up
6: xy down
```

The one-body Hamiltonian includes crystal-field splittings and projected
`t2g` spin-orbit coupling. The `soc_sign` field is explicit because sign
conventions differ between full `d`-orbital and projected `t2g` descriptions.

The interaction is a Kanamori-style local interaction with:

- intra-orbital `U`,
- inter-orbital density terms `U - 2J` and `U - 3J`,
- optional spin-flip terms,
- optional pair-hopping terms.

## Future Scope

The 5-orbital Hund insulator should be added later using the same model-facing
API. Do not make it the first validation target.

Bath-coupled impurity clusters and DMRG/MPS preparation should also be added as
new backend implementations behind the same public functions.

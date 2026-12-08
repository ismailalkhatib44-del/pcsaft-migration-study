# TitanPCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation of state.

Only Julia standard-library functionality is used. External inputs are explicit component parameters; no compound database is required.

## Interfaces

```julia
using TitanPCSAFT

state = evaluate_state(
    298.15, 1.0e6,
    [1.0],
    [1.2414],
    [3.2992],
    [89.223],
    [28.0134],
    [0.0;;],
    "stable",
)

p = evaluate_pressure(
    298.15, 404.64,
    [1.0],
    [1.2414],
    [3.2992],
    [89.223],
    [0.0;;],
)

bubble = bubble_point(
    110.0,
    0.30,
    [1.2414, 1.0],
    [3.2992, 3.7039],
    [89.223, 150.030],
    [28.0134, 16.0425],
    [0.03 0.03; 0.03 0.0],
)
```

`evaluate_state` returns `rho_mol_m3`, `rho_kg_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`, `phi`, `lnphi`, and `converged`.

`evaluate_pressure` returns `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

`bubble_point` returns `P_Pa`, normalized `y_vapor`, liquid and vapor molar densities, and `converged`.

External units are K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K). Segment diameters are supplied in angstrom. Segment energies are supplied as epsilon/k in kelvin.

The implementation uses `R = 8.31446261815324 J/(mol K)`, Avogadro's constant `6.02214076e23 mol^-1`, and `1 angstrom = 1e-10 m`.

The residual entropy follows the fixed-density convention represented by the supplied reference values:
`Sres = (Hres - Ares)/T - R*(Z - 1)`.

The implementation supports non-associating one- and two-component systems. Association, polar contributions, compound-name databases, and external packages are intentionally outside scope.
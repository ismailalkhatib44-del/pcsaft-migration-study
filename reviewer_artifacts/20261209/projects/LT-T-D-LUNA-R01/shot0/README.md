# Self-contained Julia PC-SAFT

This project implements the non-associating Perturbed-Chain Statistical Associating Fluid Theory equation of state for one- and two-component systems.

Only Julia standard-library functionality is used.

## Public functions

```julia
using YourModule

state = evaluate_state(
    298.15, 1.0e6,
    [1.0], [1.2414], [3.2992], [89.223],
    [28.0134], zeros(1, 1), "stable"
)

pressure = evaluate_pressure(
    298.15, 400.0,
    [1.0], [1.2414], [3.2992], [89.223],
    zeros(1, 1)
)

bubble = bubble_point(
    110.0, 0.5,
    [1.2414, 1.0],
    [3.2992, 3.7039],
    [89.223, 150.030],
    [28.0134, 16.0425],
    [0.0 0.030; 0.030 0.0]
)
```

External units are:

- temperature: K;
- pressure: Pa;
- molar density: mol/m³;
- mass density: kg/m³;
- Helmholtz energy and enthalpy: J/mol;
- entropy: J/(mol K);
- segment diameter: Å;
- segment energy: epsilon/k in K;
- molar mass: g/mol.

The implementation uses `R = 8.31446261815324 J/(mol K)` and
`N_A = 6.02214076e23 mol⁻¹`. Segment number, diameter, energy,
molar mass, composition, and `kij` are supplied explicitly; no component
database is used.

`evaluate_state` returns `rho_mol_m3`, `rho_kg_m3`, `Z`,
`Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`, `phi`, `lnphi`, and
`converged`.

`evaluate_pressure` returns `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

`bubble_point` accepts either a scalar first liquid fraction or a
length-two liquid composition vector. It returns pressure, normalized
vapor composition, both phase densities, and `converged`.

Association and polar contributions are outside the scope of this
submission.
# PCSAFT

Self-contained Julia implementation of the non-associating Gross-Sadowski PC-SAFT equation of state for pure fluids and binary mixtures.

The external units are:

- Temperature: K
- Pressure: Pa
- Molar density: mol/m^3
- Mass density: kg/m^3
- Energy: J/mol
- Segment diameter: angstrom
- Segment energy: epsilon/k in K

The gas constant is `R = 8.31446261815324 J/(mol K)` and Avogadro's constant is `6.02214076e23 mol^-1`.

Load the project and call:

```julia
using PCSAFT

state = evaluate_state(T, P, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, "stable")
pressure = evaluate_pressure(T, rho, x, m, sigma_A, epsilon_K, kij)
bubble = bubble_point(T, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
```

`phase` may be `"stable"`, `"vapor"`, or `"liquid"`. For a binary bubble calculation, `x_liquid` may be either the component-1 mole fraction or a two-element composition vector. All compositions are normalized internally. The returned `converged` flag must be checked for difficult states.
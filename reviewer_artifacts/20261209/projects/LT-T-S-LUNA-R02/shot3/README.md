# YourModule

Self-contained Julia implementation of the non-associating Perturbed-Chain Statistical Associating Fluid Theory equation of state.

External inputs use SI units except for segment diameter and segment energy:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- mass density: kg/m³
- Helmholtz energy and enthalpy: J/mol
- entropy: J/(mol K)
- segment diameter: Å
- segment energy `epsilon_K`: epsilon/k in K
- molar mass: g/mol

The gas constant is `R = 8.31446261815324 J/(mol K)`. The Avogadro constant is `6.02214076e23 mol^-1`.

Public interfaces:

```text
evaluate_state(T, P, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)
evaluate_pressure(T, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
bubble_point(T, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
```

`phase` may be `"stable"`, `"vapor"`, or `"liquid"`. Returned state and pressure results include `converged`; unsuccessful numerical calculations return nonfinite values with `converged = false`.

Only non-associating PC-SAFT terms are implemented. Association and polar contributions are outside scope.
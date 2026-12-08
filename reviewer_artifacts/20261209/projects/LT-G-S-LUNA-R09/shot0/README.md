# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation of state.

The project uses only Julia standard functionality. External inputs use SI units:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- energy outputs: J/mol
- entropy outputs: J/(mol K)
- `sigma_A`: segment diameter in Å
- `epsilon_K`: segment energy parameter ε/k in K
- molar mass: g/mol

The exported interfaces are:

```julia
using PCSAFT

evaluate_state(T, P, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, "stable")
evaluate_pressure(T, rho, x, m, sigma_A, epsilon_K, kij)
bubble_point(T, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
```

`x` is normalized internally. `kij` must be symmetric with a zero diagonal. The model includes the ideal, hard-chain, and dispersive contributions; association and polar terms are not included.

Constants are `R = 8.31446261815324 J/(mol K)` and `N_A = 6.02214076e23 mol⁻¹`. Temperature-dependent segment diameters and the universal Gross–Sadowski dispersion coefficients are implemented from the supplied 2001 formulation.

All calculations return `converged`; unsuccessful density or phase calculations return `false` with `NaN` result fields.
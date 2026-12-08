# PCSAFT

Self-contained Julia implementation of the non-associating Perturbed-Chain
SAFT equation of state of Gross and Sadowski (2001).

The implementation uses SI units externally:

- Temperature: K
- Pressure: Pa
- Molar density: mol/m³
- Mass density: kg/m³
- Energy: J/mol
- Entropy: J/(mol K)
- Segment diameter: Å
- Segment energy: epsilon/k in K

The public API is:

```julia
using PCSAFT

evaluate_state(T, P, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, "stable")
evaluate_pressure(T, rho, x, m, sigma_A, epsilon_K, kij)
bubble_point(T, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
```

`m`, `sigma_A`, `epsilon_K`, and molar masses must be supplied in the same
component order as `x`. `kij` must be a symmetric matrix with zero diagonal.
Compositions are normalized internally after validating that all entries are
positive.

The returned state contains molar density, mass density, compressibility,
residual Helmholtz energy, residual enthalpy, residual entropy, `lnphi`, `phi`,
and `converged`. `evaluate_pressure` returns pressure, compressibility factor,
residual Helmholtz energy, and `converged`. `bubble_point` is restricted to
binary mixtures and returns pressure, vapor composition, both phase densities,
and `converged`.

Only Julia standard functionality is used. The numerical constants are those
specified in the Gross–Sadowski formulation, with
`R = 8.31446261815324 J/(mol K)` and `N_A = 6.02214076e23 mol⁻¹`.
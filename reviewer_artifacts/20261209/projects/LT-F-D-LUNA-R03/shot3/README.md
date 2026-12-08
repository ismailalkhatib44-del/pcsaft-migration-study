# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation of state.

The implementation supports one- and two-component systems with explicit component parameters. No external packages are used.

External units are:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- mass density: kg/m³
- energy: J/mol
- entropy: J/(mol K)
- `sigma_A`: Å
- `epsilon_K`: ε/k in K

The gas constant is `R = 8.31446261815324 J/(mol K)`. Internal molecular number density uses `N_A = 6.022e23 mol⁻¹` and `1 m³ = 1e30 Å³`.

The residual entropy returned by `evaluate_state` uses the specified-volume convention:

`Sres/R = -a_res - T(∂a_res/∂T)_{rho,x}`.

The public entry points are defined in `submission.toml`:

```julia
evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)
bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
```

`phase` is `"stable"`, `"vapor"`, or `"liquid"`. Invalid dimensions, compositions, temperatures, pressures, and molecular parameters raise `ArgumentError`. Numerical failures are returned with `converged = false`.
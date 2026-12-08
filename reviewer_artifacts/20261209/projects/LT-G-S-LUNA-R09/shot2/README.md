# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation of state.

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). Segment diameters are supplied in Å and segment energies as ε/k in K.

The public interfaces are:

```julia
using PCSAFT

evaluate_state(T, P, x, m, sigma_A, epsilon_K,
               molar_mass_g_mol, kij, "stable")

evaluate_pressure(T, rho, x, m, sigma_A, epsilon_K, kij)

bubble_point(T, x_liquid, m, sigma_A, epsilon_K,
             molar_mass_g_mol, kij)
```

The implementation uses only Julia standard functionality and includes density-root selection, fugacity coefficients, residual caloric properties, and binary bubble-point calculations.

Constants are `R = 8.31446261815324 J/(mol K)` and `N_A = 6.02214076e23 mol⁻¹`. Unsuccessful calculations return `converged = false`; invalid inputs raise `ArgumentError`.
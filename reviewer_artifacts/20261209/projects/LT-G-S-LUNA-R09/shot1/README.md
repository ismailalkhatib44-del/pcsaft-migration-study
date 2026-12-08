# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation of state.

External inputs use SI units: K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). Segment diameters are supplied in Å and segment energies as ε/k in K.

The public interfaces are:

```julia
using PCSAFT

evaluate_state(T, P, x, m, sigma_A, epsilon_K,
               molar_mass_g_mol, kij, "stable")

evaluate_pressure(T, rho, x, m, sigma_A, epsilon_K, kij)

bubble_point(T, x_liquid, m, sigma_A, epsilon_K,
             molar_mass_g_mol, kij)
```

Only Julia base functionality is used. The implementation includes temperature-dependent segment diameters, hard-chain terms, Gross–Sadowski dispersion coefficients, fugacity coefficients, caloric residual properties, density-root selection, and binary bubble-point calculations.

The gas constant is `R = 8.31446261815324 J/(mol K)` and Avogadro’s constant is `N_A = 6.02214076e23 mol⁻¹`.

All calculations report a `converged` flag. Invalid inputs raise `ArgumentError`; unsuccessful numerical calculations return nonfinite result fields with `converged = false`.
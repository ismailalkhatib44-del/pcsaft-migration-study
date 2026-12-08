# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation of state.

The public API is:

```julia
using PCSAFT

evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
               molar_mass_g_mol, kij, phase)

evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
             molar_mass_g_mol, kij)
```

External units are SI: K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). Segment diameters are supplied in Å and segment energies as epsilon/k in K.

The implementation supports one- and two-component mixtures, temperature-dependent Barker–Henderson diameters, hard-chain reference terms, Gross–Sadowski dispersion terms, fugacity coefficients, residual caloric properties, density-root selection, and binary bubble-point calculations.

Only Julia Base functionality is used.
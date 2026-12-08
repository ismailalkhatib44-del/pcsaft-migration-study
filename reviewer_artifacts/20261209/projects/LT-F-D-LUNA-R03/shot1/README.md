# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation of state for one- and two-component systems.

Only Julia standard-library functionality is used. Component parameters are supplied explicitly.

## Interfaces

The submission manifest exposes:

- `evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`
- `evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)`
- `bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)`

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). `sigma_A` is supplied in angstrom and `epsilon_K` is supplied as epsilon/k in kelvin.

The gas constant is `R = 8.31446261815324 J/(mol K)`. Internal conversions use `N_A = 6.022e23 mol⁻¹` and `1 m³ = 1e30 Å³`.

State results include molar density, mass density, compressibility factor, residual Helmholtz energy, residual enthalpy, residual entropy, fugacity coefficients, and a `converged` flag.
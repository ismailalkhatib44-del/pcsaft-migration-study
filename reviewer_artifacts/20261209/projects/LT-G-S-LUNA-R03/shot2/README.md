# PCSAFT

Self-contained Julia implementation of the non-associating perturbed-chain
SAFT equation of state of Gross and Sadowski (2001).

The public interfaces are:

```julia
using PCSAFT

evaluate_state(T, P, x, m, sigma_A, epsilon_K,
               molar_mass_g_mol, kij, "stable")

evaluate_pressure(T, rho, x, m, sigma_A, epsilon_K, kij)

bubble_point(T, x_liquid, m, sigma_A, epsilon_K,
             molar_mass_g_mol, kij)
```

External units are SI: K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K).
Segment diameters are supplied in angstroms. `epsilon_K` is epsilon divided
by Boltzmann's constant.

Constants used are:

- `R = 8.31446261815324 J/(mol K)`
- `NA = 6.02214076e23 mol⁻¹`
- `KB = R / NA`

The implementation supports one- and two-component non-associating systems,
temperature-dependent Barker-Henderson diameters, Gross-Sadowski universal
dispersion coefficients, Lorentz-Berthelot mixing, symmetric binary
interaction parameters, density-root selection, fugacity coefficients, and
residual caloric properties.

Invalid dimensions, compositions, temperatures, pressures, densities, and
component parameters raise `ArgumentError`. Numerical failures are reported
with `converged = false`.
# PCSAFT

Self-contained Julia implementation of the non-associating perturbed-chain
SAFT equation of state of Gross and Sadowski (2001).

Public interfaces:

```julia
using PCSAFT

state = evaluate_state(T, P, x, m, sigma_A, epsilon_K,
                       molar_mass_g_mol, kij, "stable")
p = evaluate_pressure(T, rho, x, m, sigma_A, epsilon_K, kij)
bubble = bubble_point(T, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
```

External units are SI: K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K).
Segment diameters are supplied in angstroms. `epsilon_K` is epsilon divided
by Boltzmann's constant.

The implementation uses the Gross-Sadowski universal power-series constants,
temperature-dependent Barker-Henderson diameters, Lorentz-Berthelot segment
mixing, symmetric binary `kij`, density-root selection, fugacity
coefficients, and numerical thermodynamic derivatives. Association and polar
terms are outside scope.

The gas constant is
`R = 8.31446261815324 J/(mol K)`.
Avogadro's constant is `6.02214076e23 mol⁻¹`.

`evaluate_state` returns molar density, mass density, compressibility factor,
residual Helmholtz energy, residual enthalpy, residual entropy, fugacity
coefficients, and a `converged` flag. Invalid dimensions, compositions,
temperatures, pressures, and component parameters raise `ArgumentError`.
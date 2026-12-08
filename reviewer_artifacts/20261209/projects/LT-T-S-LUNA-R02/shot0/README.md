# YourModule

Self-contained Julia implementation of the non-associating Perturbed-Chain SAFT equation of state.

The implementation supports one- and two-component systems with explicit PC-SAFT parameters:

- temperature in K
- pressure in Pa
- molar density in mol/m³
- mass density in kg/m³
- molar mass in g/mol
- segment diameter in Å
- segment energy parameter epsilon/k in K
- Helmholtz energy in J/mol
- enthalpy in J/mol
- entropy in J/(mol K)

Only Julia standard functionality is used. The gas constant is
`R = 8.31446261815324 J/(mol K)`. The Avogadro constant is
`6.02214076e23 mol^-1`.

Typical calls are:

`evaluate_state(T, P, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, "stable")`

`evaluate_pressure(T, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`

`bubble_point(T, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)`

The model is non-associating; association and polar contributions are intentionally excluded. The returned `converged` field must be checked. Residual entropy follows the constant-density Helmholtz convention used in the supplied PC-SAFT equations.
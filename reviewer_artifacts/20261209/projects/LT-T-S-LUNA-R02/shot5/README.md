# YourModule

Self-contained Julia implementation of the non-associating PC-SAFT equation of state.

Public interfaces:

- `evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)`
- `evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`
- `bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)`

External inputs use kelvin, pascal, mol/m³, kg/m³, J/mol, and J/(mol K). Segment diameter is supplied in angstrom and segment energy as epsilon/k in kelvin.

The implementation uses `R = 8.31446261815324 J/(mol K)` and
`N_A = 6.02214076e23 mol⁻¹`. It models non-associating PC-SAFT components only.
# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation of state.

The implementation uses only Julia standard functionality. External inputs use SI units except for `sigma_A`, supplied in angstroms.

Public functions:

- `evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)`
- `evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`
- `bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)`

The gas constant is `R = 8.31446261815324 J/(mol K)`. The Avogadro constant is
`N_A = 6.02214076e23 mol^-1`. Density conversion uses
`1 Å^3 = 1e-30 m^3`.

Returned quantities use K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K), with segment
diameter in angstroms and segment energy in kelvin supplied as inputs.

Invalid inputs raise `ArgumentError`. Numerical failures are reported with
`converged = false`.
# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation of state.

Public functions:

- `evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)`
- `evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`
- `bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)`

External units are SI except for `sigma_A`, supplied in angstroms.

The gas constant is `R = 8.31446261815324 J/(mol K)`.
The Avogadro constant is `N_A = 6.02214076e23 mol^-1`.
One angstrom is `1e-10 m`.

State results expose both contract-oriented density names (`rho_mol_m3`, `rho_mass_kg_m3`) and public-reference names (`molar_density_mol_m3`, `mass_density_kg_m3`).
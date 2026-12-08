# PC-SAFT in Julia

This project provides a self-contained Julia implementation of the non-associating PC-SAFT equation of state for pure fluids and binary mixtures.

Only Julia standard-library functionality is used. External inputs are SI quantities except for segment diameter in angstrom and segment energy `epsilon/k` in kelvin.

The public interfaces are:

- `evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)`
- `evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`
- `bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)`

The implementation uses `R = 8.31446261815324 J/(mol K)` and Avogadro's constant `N_A = 6.02214076e23 mol^-1`.

The manifest is `submission.toml`, and the entry module is `src/PCSAFT.jl`.
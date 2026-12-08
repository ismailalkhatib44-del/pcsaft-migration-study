# YourModule

Self-contained Julia implementation of the non-associating Perturbed-Chain SAFT equation of state.

The implementation supports one- and two-component systems with explicit PC-SAFT parameters and uses SI units externally. Segment diameters are supplied in angstroms and molar masses in g/mol.

The gas constant is `R = 8.31446261815324 J/(mol K)` and the Avogadro constant is `6.02214076e23 mol^-1`.

Typical calls:

`evaluate_state(T, P, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, "stable")`

`evaluate_pressure(T, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`

`bubble_point(T, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)`

Check the returned `converged` field. Association and polar contributions are excluded.
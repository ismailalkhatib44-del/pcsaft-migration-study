# PC-SAFT

Self-contained Julia implementation of the non-associating perturbed-chain SAFT equation of state of Gross and Sadowski (2001).

External units are K, Pa, mol/m^3, kg/m^3, J/mol, and J/(mol K). Segment diameters are supplied as `sigma_A` in angstrom and segment energies as `epsilon_K = epsilon/k` in kelvin.

The public entry points are:

- `evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)`
- `evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`
- `bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)`

The implementation uses only Julia Base functionality. Constants are `R = 8.31446261815324 J/(mol K)` and `N_A = 6.02214076e23 mol^-1`. The reported compressibility factor is `Z`, not `Z - 1`.
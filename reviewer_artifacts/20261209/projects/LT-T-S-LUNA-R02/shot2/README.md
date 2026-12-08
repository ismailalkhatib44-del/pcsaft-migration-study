# YourModule

Self-contained Julia implementation of the non-associating Perturbed-Chain Statistical Associating Fluid Theory equation of state.

Public inputs use SI units: temperature in K, pressure in Pa, molar density in mol/m³, mass density in kg/m³, energy in J/mol, and heat capacity in J/(mol K). Segment diameters are supplied in angstroms, molar masses in g/mol, and segment energies as epsilon/k in K.

The gas constant is `R = 8.31446261815324 J/(mol K)`. The Avogadro constant is `6.02214076e23 mol^-1`.

Interfaces:

- `evaluate_state(T, P, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)`
- `evaluate_pressure(T, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`
- `bubble_point(T, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)`

The returned named tuples include `converged`; unsuccessful calculations return nonfinite values with `converged = false`. Association and polar contributions are outside scope.
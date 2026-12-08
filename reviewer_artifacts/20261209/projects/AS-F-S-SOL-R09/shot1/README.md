# PCSAFT.jl

This project implements the original non-associating Gross–Sadowski PC-SAFT equation of state for pure fluids and binary mixtures using only Julia Base.

The submission manifest is `submission.toml`, and the entry file is `src/PCSAFT.jl`.

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). Segment diameters are supplied in angstrom, molar masses in g/mol, and `epsilon_K` is epsilon divided by Boltzmann's constant in kelvin.

Constants:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol^-1`
- `1 angstrom = 1e-10 m`

The public interfaces are:

- `evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)`
- `evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`
- `bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)`

Valid phase selectors are `"stable"`, `"vapor"`, and `"liquid"`. The homogeneous-state result includes both `rho_mol_m3` and its descriptive alias `molar_density_mol_m3`, along with mass density, compressibility, residual properties, fugacity coefficients, and convergence status.

The implementation validates dimensions, normalized compositions, positive thermodynamic inputs, and symmetric zero-diagonal interaction matrices. Density roots are bounded below the hard-sphere close-packing limit. Stable-root selection minimizes the residual Gibbs criterion. Residual entropy follows the fixed-volume convention represented in the supplied reference data.
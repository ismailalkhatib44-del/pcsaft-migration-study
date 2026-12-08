# PC-SAFT in Julia

Self-contained Julia implementation of the non-associating Perturbed-Chain
Statistical Associating Fluid Theory equation of state.

The implementation supports pure fluids and binary mixtures with explicit
component parameters. External units are SI, except that segment diameter is
provided in angstroms and segment energy is provided as epsilon/k in kelvin.

Public interfaces:

- `evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)`
- `evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`
- `bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)`

Constants:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol^-1`
- `1 Å = 1e-10 m`

The entropy output follows the fixed-volume residual convention used by the
reference rows:

`Sres/R = -T*(∂(Ares/RT)/∂T)_rho - Ares/RT`.

The submission manifest is `submission.toml`; the entry module is
`src/PCSAFT.jl`.
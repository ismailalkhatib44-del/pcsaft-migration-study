# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation of state using only Julia standard-library functionality.

Public interfaces are defined in `submission.toml`:

- `evaluate_state`
- `evaluate_pressure`
- `bubble_point`

External units are K, Pa, mol/m³, kg/m³, J/mol, J/(mol K), g/mol, and Å for segment diameters. The implementation uses:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.0221413e23 mol⁻¹`
- `1 Å = 1e-10 m`

The implementation supports one- and two-component non-associating systems. Association and polar terms are outside scope.

State results include `rho_mol_m3`, `mass_density_kg_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`, `lnphi`, `phi`, and `converged`.

The density conversion from reduced packing fraction uses molecular density in molecules/Å³ and converts by division by `N_A * (1 Å)^3`.
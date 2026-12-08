# YourModule

Self-contained Julia implementation of non-associating PC-SAFT using only Julia standard-library functionality.

The manifest is `submission.toml`, with entry file `src/YourModule.jl` and interfaces:

- `evaluate_state`
- `evaluate_pressure`
- `bubble_point`

External units are SI: K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). Segment diameters are supplied in angstroms. The implementation uses:

- `R = 8.31446261815324 J/(mol K)`
- `NA = 6.02214076e23 mol⁻¹`
- `1 Å³ = 1e-30 m³`

Only hard-chain and dispersive PC-SAFT contributions are included. Association and polar terms are outside scope. State results expose both the contract density names (`rho_mol_m3`, `rho_kg_m3`) and the public comparison names (`molar_density_mol_m3`, `mass_density_kg_m3`).
# PC-SAFT in Julia

Self-contained non-associating PC-SAFT implementation for pure fluids and binary mixtures.

Inputs use SI units except `sigma_A`, which is supplied in ångström:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- mass density: kg/m³
- segment energy `epsilon_K`: K
- molar mass: g/mol

The implementation uses Gross–Sadowski universal coefficients, temperature-dependent hard-segment diameters, hard-chain and dispersive contributions, Berthelot–Lorentz combining rules, and symmetric binary `kij` values. Association and polar terms are excluded.

The gas constant is `R = 8.31446261815324 J/(mol K)` and Avogadro's constant is `6.02214076e23 mol⁻¹`.

The manifest is `submission.toml`; the entry module is `src/PCSAFT.jl`. Public state results include both the contract names `rho_mol_m3` and `rho_kg_m3` and the descriptive aliases `molar_density_mol_m3` and `mass_density_kg_m3`.
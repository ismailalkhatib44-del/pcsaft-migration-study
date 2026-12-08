# PC-SAFT in Julia

Self-contained non-associating PC-SAFT implementation for pure fluids and binary mixtures.

Inputs use SI units except `sigma_A`, supplied in ångström:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- mass density: kg/m³
- segment energy `epsilon_K`: K
- molar mass: g/mol

The implementation uses the Gross–Sadowski universal coefficients, temperature-dependent hard-segment diameters, hard-chain and dispersive contributions, Berthelot–Lorentz combining rules, and symmetric binary `kij` values. Association and polar terms are excluded.

The gas constant is `R = 8.31446261815324 J/(mol K)`. Avogadro’s constant is `6.02214076e23 mol⁻¹`.

The manifest is `submission.toml`; the entry module is `src/PCSAFT.jl`. State results include the required density fields and descriptive density aliases.
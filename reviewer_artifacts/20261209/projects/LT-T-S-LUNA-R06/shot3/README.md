# YourModule

Self-contained Julia implementation of non-associating PC-SAFT using only Julia standard-library functionality.

The manifest is `submission.toml`. It exposes:

- `evaluate_state`
- `evaluate_pressure`
- `bubble_point`

External units are SI: K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). Segment diameters are supplied in angstroms.

Constants:

- `R = 8.31446261815324 J/(mol K)`
- `NA = 6.02214076e23 mol⁻¹`
- `1 Å³ = 1e-30 m³`

The implementation includes the Gross–Sadowski hard-chain and dispersive PC-SAFT terms for non-associating systems. Association and polar terms are outside scope.

`evaluate_state` returns both contract names and comparison aliases for molar and mass density, together with `Z`, residual Helmholtz energy, residual enthalpy, residual entropy, fugacity coefficients, and a convergence flag.
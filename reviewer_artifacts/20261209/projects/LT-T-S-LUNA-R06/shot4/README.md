# YourModule

Self-contained Julia implementation of non-associating PC-SAFT using only Julia standard-library functionality.

The manifest is `submission.toml`; the entry point is `src/YourModule.jl`.

Public functions:

- `evaluate_state`
- `evaluate_pressure`
- `bubble_point`

External units are SI: K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). Segment diameters are supplied in angstroms.

Constants used are `R = 8.31446261815324 J/(mol K)`, `NA = 6.02214076e23 mol⁻¹`, and `1 Å³ = 1e-30 m³`.

The implementation covers one- and two-component non-associating PC-SAFT systems, including hard-chain and dispersive contributions. Association and polar terms are outside scope.
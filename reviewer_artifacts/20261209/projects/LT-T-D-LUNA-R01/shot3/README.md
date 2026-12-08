# Self-contained Julia PC-SAFT

This project implements non-associating PC-SAFT for one- and two-component
systems using only Julia standard-library functionality.

Public interfaces:

- `evaluate_state`
- `evaluate_pressure`
- `bubble_point`

External units are K, Pa, mol/m³, kg/m³, J/mol, J/(mol K), angstroms for
segment diameter, kelvin for epsilon/k, and g/mol for molar mass.

Constants used are:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol⁻¹`
- `1 Å = 1e-10 m`

Association and polar contributions are outside scope. The manifest is in
`submission.toml`; the entry module is `src/YourModule.jl`.
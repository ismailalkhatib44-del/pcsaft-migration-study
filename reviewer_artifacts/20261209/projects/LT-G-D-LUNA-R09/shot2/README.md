# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation of state.

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). Segment diameters are supplied in Å and molar masses in g/mol.

Constants:

- `R = 8.31446261815324 J/(mol K)`
- `NA = 6.02214076e23 mol⁻¹`
- `1 m³ = 10³⁰ Å³`

The public interfaces are declared in `submission.toml`:

- `evaluate_state`
- `evaluate_pressure`
- `bubble_point`

Only Julia standard-library functionality is used. The implementation supports one- and two-component non-associating systems, symmetric binary interaction parameters, density-root phase selection, fugacity coefficients, and residual caloric properties.
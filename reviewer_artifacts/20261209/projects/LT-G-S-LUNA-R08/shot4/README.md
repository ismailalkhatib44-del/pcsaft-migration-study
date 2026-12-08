# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation of state.

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). Segment diameters are supplied in Å, segment energies in K, and molar masses in g/mol.

The public interfaces are defined in `submission.toml`:

- `evaluate_state`
- `evaluate_pressure`
- `bubble_point`

The implementation uses only Julia standard-library functionality.

Constants:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076 × 10²³ mol⁻¹`

The implementation supports one- and two-component non-associating systems, symmetric `kij` matrices, vapor/liquid/stable phase selection, fixed-density pressure evaluation, and binary isothermal bubble-point calculations.
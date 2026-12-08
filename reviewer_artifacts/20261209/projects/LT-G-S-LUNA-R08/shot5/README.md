# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation of state.

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). Segment diameters are supplied in Å, segment energies are supplied as ε/k in K, and molar masses are supplied in g/mol.

The public manifest is `submission.toml`. It exposes:

- `evaluate_state`
- `evaluate_pressure`
- `bubble_point`

Only Julia base functionality is used.

Constants:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076 × 10²³ mol⁻¹`
- `k_B = R/N_A J/K`

The implementation supports one- and two-component non-associating systems, symmetric binary interaction matrices, vapor/liquid/stable phase selection, fixed-density pressure evaluation, and isothermal binary bubble-point calculations.
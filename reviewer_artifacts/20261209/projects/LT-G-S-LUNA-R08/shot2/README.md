# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation of state.

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). Segment diameters are supplied in Å, segment energies in K, and molar masses in g/mol.

The public interfaces are defined in `submission.toml`:

- `evaluate_state`
- `evaluate_pressure`
- `bubble_point`

Only Julia standard-library functionality is used. The implementation supports one- and two-component mixtures with symmetric binary interaction parameters.
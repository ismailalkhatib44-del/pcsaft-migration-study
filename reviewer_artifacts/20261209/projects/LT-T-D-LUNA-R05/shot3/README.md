# PCSAFTModel

Self-contained Julia implementation of non-associating PC-SAFT for one- and two-component systems.

The manifest exposes `evaluate_state`, `evaluate_pressure`, and `bubble_point`.

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). Segment diameters are supplied in Å and molar masses in g/mol.

The implementation uses the Gross–Sadowski universal coefficients, temperature-dependent Barker–Henderson collision diameters, Lorentz diameter mixing, Berthelot energy mixing, and symmetric binary interaction parameters.

The universal second-order dispersion coefficients use the published Gross–Sadowski Table 1 values.

Only Julia standard-library functionality is required.
# YourModule

Self-contained Julia implementation of non-associating PC-SAFT for one- and two-component systems.

The public interfaces are `evaluate_state`, `evaluate_pressure`, and `bubble_point`. Inputs use SI units except segment diameter, supplied in angstroms. The implementation uses only Julia standard-library functionality.

Constants: `R = 8.31446261815324 J/(mol K)`, `NA = 6.02214076e23 mol^-1`, and `1 Å^3 = 1e-30 m^3`.
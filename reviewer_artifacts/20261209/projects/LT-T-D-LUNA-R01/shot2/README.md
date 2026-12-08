# Self-contained Julia PC-SAFT

This project provides a standard-library-only Julia implementation of the
non-associating Perturbed-Chain Statistical Associating Fluid Theory equation
of state for one- and two-component systems.

The public interfaces are `evaluate_state`, `evaluate_pressure`, and
`bubble_point`. External units are K, Pa, mol/m³, kg/m³, J/mol, J/(mol K),
angstroms for segment diameter, kelvin for epsilon/k, and g/mol for molar
mass.

The implementation uses:

- `R = 8.31446261815324 J/(mol K)`;
- `N_A = 6.02214076e23 mol⁻¹`;
- `1 Å = 1e-10 m`.

Association and polar terms are outside scope. The manifest is in
`submission.toml`, and the entry module is `src/YourModule.jl`.
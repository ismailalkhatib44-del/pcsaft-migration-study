# YourModule

Self-contained Julia implementation of the non-associating PC-SAFT equation of state using only Julia standard-library functionality.

The public interfaces are declared in `submission.toml`:

- `evaluate_state`
- `evaluate_pressure`
- `bubble_point`

External units are SI except for `sigma_A`, which is supplied in angstroms. Temperature is K, pressure is Pa, molar density is mol/m³, mass density is kg/m³, Helmholtz energy is J/mol, and entropy is J/(mol K).

The implementation uses `R = 8.31446261815324 J/(mol K)`, `NA = 6.02214076e23 mol⁻¹`, and `1 Å³ = 1e-30 m³`.

Only hard-chain and dispersive PC-SAFT terms are included. Association and polar terms are outside the scope of this project.
# PC-SAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation of state.

The implementation uses only Julia standard-library functionality.

Public interfaces are defined by `submission.toml`:

- `evaluate_state`
- `evaluate_pressure`
- `bubble_point`

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). Segment diameters are supplied in Å and energy parameters as epsilon/k in K. Internally, densities use the published Å-based PC-SAFT convention.

Constants:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol⁻¹`

The residual entropy returned by `evaluate_state` follows the fixed-density Helmholtz derivative convention used by the supplied reference values. The model supports arbitrary positive component parameters, normalized compositions, and symmetric zero-diagonal binary interaction matrices. Association and polar terms are outside scope.
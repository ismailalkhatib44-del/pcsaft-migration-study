# PC-SAFT Julia implementation

Self-contained Julia 1.6 implementation of the non-associating perturbed-chain SAFT equation of state of Gross and Sadowski (2001).

The implementation supports one- and two-component systems with explicit component parameters.

External units:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- mass density: kg/m³
- segment diameter: Å
- epsilon/k: K
- molar mass: g/mol
- energy: J/mol
- entropy: J/(mol K)

Constants:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol⁻¹`

Public functions are `evaluate_state`, `evaluate_pressure`, and `bubble_point`. The manifest in `submission.toml` identifies the entry file and function names.
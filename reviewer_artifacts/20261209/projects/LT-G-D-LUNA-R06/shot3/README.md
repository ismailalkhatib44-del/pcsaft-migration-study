# PC-SAFT Julia implementation

Self-contained Julia 1.6 implementation of the non-associating perturbed-chain SAFT equation of state of Gross and Sadowski (2001).

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K), except segment diameter in Å, epsilon/k in K, and molar mass in g/mol.

The residual entropy returned by `evaluate_state` follows the fixed-density, fixed-temperature derivative convention used by the reference calculations.

Constants:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol⁻¹`

Public interfaces are `evaluate_state`, `evaluate_pressure`, and `bubble_point`.
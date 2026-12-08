# PCSAFT

Self-contained Julia implementation of the non-associating perturbed-chain
SAFT equation of state of Gross and Sadowski.

External units are SI: K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K).
The segment diameter input `sigma_A` is supplied in ångström.

The residual entropy returned by `evaluate_state` follows the fixed-density
(v,T) convention used by the supplied reference results.

Constants:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol⁻¹`
- `k_B = R / N_A`

Public entry points are `evaluate_state`, `evaluate_pressure`, and
`bubble_point`, as declared in `submission.toml`.
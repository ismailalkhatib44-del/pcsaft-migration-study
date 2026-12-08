# PC-SAFT

Self-contained Julia implementation of non-associating perturbed-chain SAFT using only Julia functionality.

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). Segment diameter `sigma_A` is supplied in Å and `epsilon_K` is ε/k in K.

Constants:

- `R = 8.31446261815324 J/(mol K)`
- `NA = 6.02214076e23 mol⁻¹`

Entry points are `evaluate_state`, `evaluate_pressure`, and `bubble_point`. The implementation includes Gross–Sadowski PC-SAFT reference and dispersion terms, mixing rules, density-root selection, fugacity coefficients, and binary bubble-point calculations.
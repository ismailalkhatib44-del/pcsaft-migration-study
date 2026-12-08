# PC-SAFT

Self-contained Julia 1.6 implementation of the non-associating perturbed-chain SAFT equation of state of Gross and Sadowski (2001).

External units are SI: K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). The `sigma_A` input is in angstrom and `epsilon_K` is ε/k in kelvin.

The implementation uses:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol⁻¹`
- `1 mol/m³ = N_A × 10⁻³⁰ Å⁻³`

Public functions are `evaluate_state`, `evaluate_pressure`, and `bubble_point`. The implementation supports pure fluids and mixtures, symmetric `kij` matrices represented either as Julia matrices or nested vectors, Barker–Henderson segment diameters, hard-chain and dispersion contributions, fugacity coefficients, thermodynamic residual properties, density-root phase selection, and binary bubble-point calculations.
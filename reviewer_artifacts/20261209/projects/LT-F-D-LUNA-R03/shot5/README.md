# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation of state.

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). `sigma_A` is supplied in Å and `epsilon_K` is ε/k in K.

The gas constant is `R = 8.31446261815324 J/(mol K)`. Internal molecular density uses `N_A = 6.022e23 mol⁻¹` and `1 m³ = 1e30 Å³`.

Entry points are `evaluate_pressure`, `evaluate_state`, and `bubble_point`, as declared in `submission.toml`. The implementation supports one- and two-component systems, symmetric binary interaction parameters, vapor/liquid/stable root selection, fugacity coefficients, and residual caloric properties.
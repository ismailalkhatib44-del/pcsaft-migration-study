# PCSAFT

Self-contained Julia 1.6 implementation of the non-associating Gross–Sadowski perturbed-chain SAFT equation of state.

External units are SI: K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). The segment diameter `sigma_A` is supplied in Å, and `epsilon_K` is ε/k in K.

Constants used are `R = 8.31446261815324 J/(mol K)` and `N_A = 6.022e23 mol⁻¹`.

The residual entropy returned by `evaluate_state` uses the fixed-volume `(v,T)` convention from the Helmholtz derivative. The manifest is in `submission.toml`; the entry module is `src/PCSAFT.jl`. It provides `evaluate_state`, `evaluate_pressure`, and `bubble_point` for one- and two-component non-associating systems.
# PC-SAFT

Self-contained Julia 1.6 implementation of the non-associating perturbed-chain SAFT equation of state of Gross and Sadowski (2001).

External units are SI: K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). `sigma_A` is supplied in Å and `epsilon_K` is ε/k in K.

Constants used are `R = 8.31446261815324 J/(mol K)` and `N_A = 6.02214076e23 mol⁻¹`.

The public interfaces are:

- `evaluate_state`
- `evaluate_pressure`
- `bubble_point`

The implementation includes the Barker–Henderson temperature-dependent segment diameter, hard-chain reference contribution, sixth-order perturbation series, Lorentz–Berthelot combining rules, and symmetric binary interaction parameters.
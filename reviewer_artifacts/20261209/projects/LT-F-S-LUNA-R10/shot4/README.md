# PC-SAFT

Self-contained Julia 1.6 implementation of the non-associating perturbed-chain SAFT equation of state of Gross and Sadowski (2001).

External units are SI: K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). The segment diameter input `sigma_A` is in angstrom and `epsilon_K` is ε/k in kelvin.

Constants used are `R = 8.31446261815324 J/(mol K)` and `N_A = 6.02214076e23 mol⁻¹`. The conversion from mol/m³ to Å⁻³ is `N_A × 10⁻³⁰`.

The public interfaces are:

- `evaluate_state`
- `evaluate_pressure`
- `bubble_point`

The implementation supports arbitrary positive component parameters, normalized compositions, symmetric binary interaction matrices, Barker–Henderson temperature-dependent segment diameters, the hard-chain reference contribution, sixth-order dispersion perturbation series, Lorentz–Berthelot combining rules, density-root phase selection, fugacity coefficients, and binary bubble-point calculations.
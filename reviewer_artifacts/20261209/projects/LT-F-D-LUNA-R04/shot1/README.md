# PCSAFT

Self-contained Julia implementation of the non-associating perturbed-chain
SAFT equation of state of Gross and Sadowski.

Only Julia standard functionality is used. The implementation supports pure
fluids and binary mixtures with explicit component parameters.

External units are K, Pa, mol/m³, g/mol, Å, K, J/mol, and J/(mol K).
The gas constant is `R = 8.31446261815324 J/(mol K)`. The internal Avogadro
constant is `6.022e23 mol^-1`.

The public functions are `evaluate_state`, `evaluate_pressure`, and
`bubble_point`. State results include `rho_mol_m3`, `mass_density_kg_m3`,
`rho_kg_m3`, `Z`, residual Helmholtz energy, residual enthalpy, residual
entropy, fugacity coefficients, and `converged`.
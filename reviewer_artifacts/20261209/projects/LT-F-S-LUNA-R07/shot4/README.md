# PC-SAFT

Self-contained Julia implementation of the non-associating perturbed-chain SAFT equation of state by Gross and Sadowski.

External units are SI: K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). Segment diameters are supplied as `sigma_A` in Å, and `epsilon_K` is ε/k in K.

Constants:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol⁻¹`
- `1 Å³ = 1e-30 m³`

The public interfaces are `evaluate_state`, `evaluate_pressure`, and `bubble_point`. State results include both `mass_density_kg_m3` and the compatibility alias `rho_mass_kg_m3`.
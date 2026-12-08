# PCSAFT

Self-contained Julia implementation of the non-associating
Gross–Sadowski perturbed-chain SAFT equation of state.

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K).
Segment diameters are supplied in Å.

Constants:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol⁻¹`
- `1 m³ = 10³⁰ Å³`

The module exports `evaluate_state`, `evaluate_pressure`, and `bubble_point`.
The state result includes both `mass_density_kg_m3` and the compatibility alias
`rho_mass_kg_m3`. `Z` is the compressibility factor, not `Z - 1`.

Association and polar contributions are outside the supported scope.
# Julia PC-SAFT

Self-contained non-associating PC-SAFT implementation for pure fluids and
binary mixtures.

The public interfaces are defined in `submission.toml`:

- `evaluate_state`
- `evaluate_pressure`
- `bubble_point`

External units are SI: K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K).
Segment diameters are supplied in Å and segment energies as ε/k in K.

The implementation uses:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol⁻¹`
- `1 Å³ = 1e-30 m³`

No external Julia packages or external data files are required.
# PC-SAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation of state.

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). Segment diameters are supplied as `sigma_A` in Å, segment energies as `epsilon_K = ε/k` in K, and molar masses as g/mol.

The implementation uses only Julia standard-library functionality and exposes the functions listed in `submission.toml`.

Constants:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol⁻¹`
- `1 Å³ = 1e-30 m³`
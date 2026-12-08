# YourModule

Self-contained Julia implementation of the non-associating Gross–Sadowski
perturbed-chain SAFT equation of state.

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). Segment
diameters are supplied in Å, segment energies as epsilon/k in K, and molar
masses in g/mol.

Constants:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol⁻¹`
- `1 Å³ = 1.0e-30 m³`

Residual entropy is reported at fixed molar volume and temperature, consistent
with the supplied PC-SAFT thermodynamic relations.

Only Julia standard-library functionality is used.
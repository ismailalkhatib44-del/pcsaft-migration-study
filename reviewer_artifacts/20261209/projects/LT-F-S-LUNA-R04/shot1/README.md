# YourModule

Self-contained Julia implementation of the non-associating Gross–Sadowski
perturbed-chain SAFT equation of state.

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). Segment
diameters are supplied in Å, segment energies as epsilon/k in K, and molar
masses in g/mol.

The gas constant is `R = 8.31446261815324 J/(mol K)` and the Avogadro
constant is `6.02214076e23 mol⁻¹`.

Public interfaces are `evaluate_state`, `evaluate_pressure`, and
`bubble_point`. Only Julia standard-library functionality is used.
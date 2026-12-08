# PCSAFT

Self-contained Julia 1.6 implementation of the non-associating Gross–Sadowski PC-SAFT equation of state.

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). Segment diameters are supplied in Å and molar masses in g/mol.

Constants:

- `R = 8.31446261815324 J/(mol K)`
- `NA = 6.02214076e23 mol⁻¹`
- `1 m³ = 10³⁰ Å³`

The manifest is `submission.toml`; the entry file is `src/PCSAFT.jl`. The exported interfaces are `evaluate_state`, `evaluate_pressure`, and `bubble_point`. Only Julia standard-library functionality is used.
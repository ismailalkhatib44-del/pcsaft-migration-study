# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation of state.

The public interfaces are declared in `submission.toml` and implemented in `src/PCSAFT.jl`.

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). Segment diameters are supplied in Å.

The gas constant is `R = 8.31446261815324 J/(mol K)`. Internal constants are
`N_A = 6.02214076e23 mol⁻¹` and `1 Å = 1e-10 m`.

The implementation supports one- and two-component non-associating systems, homogeneous states, fixed-density pressure calculations, and binary bubble-point calculations.
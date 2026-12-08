# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation of state.

The manifest is in `submission.toml`, and the implementation is in `src/PCSAFT.jl`.

Only Julia standard-library functionality is used. External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). Segment diameters are supplied in Å.

The gas constant is `R = 8.31446261815324 J/(mol K)`. Internally, `N_A = 6.02214076e23 mol⁻¹` and `1 Å = 1e-10 m`.

The implementation supports explicit one- and two-component non-associating systems, including homogeneous states, fixed-density pressure calculations, and binary bubble points.
# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for one- and two-component systems.

The manifest is `submission.toml`, and the entry file is `src/TitanPCSAFT.jl`.

External inputs use K, Pa, mol/m³, kg/m³, J/mol, J/(mol K), g/mol, Å, and epsilon/k in K. The gas constant is `R = 8.31446261815324 J/(mol K)`, and `N_A = 6.02214076e23 mol⁻¹`.

The implementation provides `evaluate_state`, `evaluate_pressure`, and `bubble_point`. Invalid dimensions, compositions, and nonpositive thermodynamic inputs are rejected. Failed density and bubble-point calculations return `converged = false`.

Residual entropy is reported using the fixed-density Helmholtz relation
`Sres/R = -T (∂a_res/∂T)_rho,x - a_res`, consistent with the supplied public reference convention.
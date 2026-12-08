# PC-SAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation of state.

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). Segment diameter `sigma_A` is supplied in Å and `epsilon_K` is ε/k in K.

Constants:

- `R = 8.31446261815324 J/(mol K)`
- `NA = 6.02214076e23 mol⁻¹`
- `1 Å = 1e-10 m`

The manifest is in `submission.toml`, with entry file `src/PCSAFT.jl`. The exported interfaces are:

- `evaluate_state`
- `evaluate_pressure`
- `bubble_point`

The implementation includes hard-chain reference and dispersion contributions, SI/angstrom unit conversion, conventional mixing rules, density-root selection, fugacity coefficients, and binary bubble-point calculations.
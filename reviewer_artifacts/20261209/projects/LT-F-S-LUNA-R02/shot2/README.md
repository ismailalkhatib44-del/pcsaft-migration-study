# PC-SAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation of state.

External units are SI:

- Temperature: K
- Pressure: Pa
- Molar density: mol/m³
- Segment diameter `sigma_A`: Å
- Segment energy `epsilon_K`: ε/k in K
- Molar mass: g/mol

The implementation uses:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol⁻¹`
- `1 Å³ = 1e-30 m³`

The manifest entry points are `evaluate_state`, `evaluate_pressure`, and `bubble_point`, implemented in `src/PCSAFT.jl`. Only Julia standard-library functionality is used.
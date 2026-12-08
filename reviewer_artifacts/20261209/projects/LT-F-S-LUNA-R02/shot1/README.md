# PC-SAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation of state.

External inputs use SI units:

- Temperature: K
- Pressure: Pa
- Molar density: mol/m³
- Segment diameter `sigma_A`: Å
- Segment energy `epsilon_K`: ε/k in K
- Molar mass: g/mol

The implementation uses `R = 8.31446261815324 J/(mol K)` and
`N_A = 6.02214076e23 mol⁻¹`.

Example:

```julia
include("src/PCSAFT.jl")
using .PCSAFT

m = [1.0]
sigma = [3.7039]
epsilon_K = [150.03]
mw = [16.0425]
kij = zeros(1, 1)

s = evaluate_state(
    298.15, 1.0e6, [1.0], m, sigma, epsilon_K, mw, kij, "stable"
)

p = evaluate_pressure(
    298.15, 404.64, [1.0], m, sigma, epsilon_K, kij
)
```

The public interfaces are `evaluate_state`, `evaluate_pressure`, and `bubble_point`. All calculations are for non-associating components; association and polar contributions are intentionally outside scope.
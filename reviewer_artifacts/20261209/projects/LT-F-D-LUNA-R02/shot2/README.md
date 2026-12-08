# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski perturbed-chain SAFT equation of state.

External units are SI, except `sigma_A`, which is supplied in Å:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- molar mass: g/mol
- segment diameter: Å
- segment energy: ε/k in K
- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.022e23 mol⁻¹`

The public entry points are defined in `submission.toml`:

```julia
include("src/PCSAFT.jl")
using .PCSAFT

state = evaluate_state(
    298.15, 1.0e7,
    [0.5, 0.5],
    [1.2414, 1.0],
    [3.2992, 3.7039],
    [89.223, 150.030],
    [28.0134, 16.0425],
    [0.0 0.030; 0.030 0.0],
    "stable"
)

pressure = evaluate_pressure(
    298.15, 1000.0,
    [0.5, 0.5],
    [1.2414, 1.0],
    [3.2992, 3.7039],
    [89.223, 150.030],
    [0.0 0.030; 0.030 0.0]
)
```

The implementation supports one- and two-component non-associating systems, symmetric binary interaction parameters, homogeneous states, fixed-density pressure calculations, and binary bubble-point calculations. Association and polar terms are outside scope.
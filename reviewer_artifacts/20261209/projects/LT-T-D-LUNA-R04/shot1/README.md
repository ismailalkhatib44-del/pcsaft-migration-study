# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation of state.

Only Julia standard-library functionality is used. Association and polar terms are outside scope.

## Interfaces

```julia
include("src/PCSAFT.jl")
using .PCSAFT

state = evaluate_state(
    298.15, 1.0e6,
    [1.0], [1.2414], [3.2992], [89.223], [28.0134],
    zeros(1, 1), "stable"
)

pressure = evaluate_pressure(
    298.15, 404.64,
    [1.0], [1.2414], [3.2992], [89.223],
    zeros(1, 1)
)

bubble = bubble_point(
    110.0, [0.5, 0.5],
    [1.2414, 1.0], [3.2992, 3.7039],
    [89.223, 150.030], [28.0134, 16.0425],
    [0.03 0.03; 0.03 0.0]
)
```

`evaluate_state` returns molar and mass density, `Z`, residual Helmholtz energy, residual enthalpy, residual entropy, fugacity coefficients, and a convergence flag.

`evaluate_pressure` evaluates the fixed-density PC-SAFT pressure.

`bubble_point` calculates an isothermal binary liquid–vapor bubble point.

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). Segment diameters are supplied in Å. The gas constant is

`R = 8.31446261815324 J/(mol K)`.

Internally, number density is converted using

`N_A = 6.02214076e23 mol⁻¹` and `1 Å = 1e-10 m`.

The implementation is parameterized by explicit component properties and does not use compound databases, case-specific values, external thermodynamic packages, or precomputed lookup tables.
# PCSAFT.jl

A self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT equation of state for pure fluids and binary mixtures.

The implementation uses only Julia Base. External units are K, Pa, mol/m³,
kg/m³, J/mol, and J/(mol K). Segment diameters are supplied in angstrom.
Constants are `R = 8.31446261815324 J/(mol K)` and
`N_A = 6.02214076e23 mol⁻¹`.

Load the module with:

```julia
include("src/PCSAFT.jl")
using .PCSAFT
```

Fixed-density pressure:

```julia
result = evaluate_pressure(
    298.15, 411.0, [1.0],
    [1.0], [3.7039], [150.03], zeros(1, 1)
)
```

Homogeneous state:

```julia
state = evaluate_state(
    298.15, 1.0e6, [1.0],
    [1.0], [3.7039], [150.03], [16.0425],
    zeros(1, 1), "stable"
)
```

The phase selector is `"stable"`, `"vapor"`, or `"liquid"`. The stable
selector compares all located density roots by residual molar Gibbs energy.

Binary bubble point:

```julia
bubble = bubble_point(
    423.15, [0.5, 0.5],
    [1.0, 2.0020], [3.7039, 3.6184],
    [150.03, 208.11], [16.0425, 44.0956],
    [0.0 0.0; 0.0 0.0]
)
```

Inputs are checked for dimensions, positivity, composition validity,
symmetric `kij`, and a zero interaction-matrix diagonal. Calculations that
cannot establish a valid state report `converged=false`.
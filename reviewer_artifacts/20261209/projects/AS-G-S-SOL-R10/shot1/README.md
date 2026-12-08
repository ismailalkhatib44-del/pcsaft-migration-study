# PCSAFT.jl

A self-contained Julia implementation of the original non-associating
Gross–Sadowski PC-SAFT equation of state.

The project supports pure fluids and binary mixtures using explicit component
parameters. It contains no compound-name lookup and uses only Julia and its
standard library.

## Conventions

External units are:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- mass density: kg/m³
- residual energies: J/mol
- residual entropy: J/(mol K)
- segment diameter `sigma_A`: Å
- segment energy `epsilon_K = epsilon/k`: K
- molar mass: g/mol

The gas constant is `8.31446261815324 J/(mol K)`. The exact SI Avogadro
constant, `6.02214076e23 mol⁻¹`, converts molar density to molecular number
density in Å⁻³.

Association and polar contributions are outside the project scope.

## Loading

```julia
include("src/PCSAFT.jl")
using .PCSAFT
```

The manifest-facing functions are `evaluate_state`, `evaluate_pressure`, and
`bubble_point`.

## Homogeneous state

```julia
state = evaluate_state(
    298.15,
    1.0e6,
    [1.0],
    [1.0],
    [3.7039],
    [150.03],
    [16.0425],
    zeros(1, 1),
    "stable",
)
```

For a binary mixture, supply two entries in each vector and a symmetric 2×2
`kij` matrix with a zero diagonal. `"vapor"` selects the lowest-density root,
`"liquid"` selects the highest-density root, and `"stable"` selects the root
with the lowest residual molar Gibbs energy.

## Fixed-density pressure

```julia
result = evaluate_pressure(
    298.15,
    400.0,
    [1.0],
    [1.0],
    [3.7039],
    [150.03],
    zeros(1, 1),
)
```

## Binary bubble point

```julia
bubble = bubble_point(
    250.0,
    [0.2, 0.8],
    [1.0, 2.0020],
    [3.7039, 3.6184],
    [150.03, 208.11],
    [16.0425, 44.0956],
    zeros(2, 2),
)
```

Bubble calculations return `converged=false` when no distinct liquid and vapor
solution is found.

## Numerical behavior

Compositions are checked for nonnegative finite entries and normalized.
Dimensions, positive temperatures and pressures, component parameters, molar
masses, and the symmetry and diagonal of `kij` are validated explicitly.

Density roots are bracketed over the physical packing-fraction interval.
Residual enthalpy and entropy use a centered fourth-order temperature
derivative at fixed molar density. Fugacity coefficients are obtained from the
residual Helmholtz-energy chemical-potential derivative.
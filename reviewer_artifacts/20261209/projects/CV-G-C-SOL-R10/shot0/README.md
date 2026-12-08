# PCSAFT.jl

A self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT equation of state. It supports pure fluids and binary mixtures using
explicit component parameters.

The implementation uses only Julia Base. External units are K, Pa, mol/m³,
kg/m³, J/mol, and J/(mol K). Segment diameters are supplied in Å. Constants are
`R = 8.31446261815324 J/(mol K)` and the exact SI Avogadro constant
`N_A = 6.02214076e23 mol⁻¹`.

## Loading

```julia
include("src/PCSAFT.jl")
using .PCSAFT
```

## Fixed-density pressure

```julia
result = evaluate_pressure(
    298.15, 411.0, [1.0],
    [1.0], [3.7039], [150.03], zeros(1, 1)
)
```

## Homogeneous state

```julia
state = evaluate_state(
    298.15, 1.0e6, [1.0],
    [1.0], [3.7039], [150.03], [16.0425],
    zeros(1, 1), "stable"
)
```

The phase selector is `"stable"`, `"vapor"`, or `"liquid"`. The stable selector
compares all located density roots by molar Gibbs energy. Returned properties
include density, compressibility factor, residual Helmholtz energy, residual
enthalpy, residual entropy, and fugacity coefficients.

`Sres_J_mol_K` is the residual entropy obtained from
`-∂Ares/∂T` at fixed molar density. Fugacity coefficients use the ideal-gas
reference at the same temperature and pressure.

## Binary bubble point

```julia
kij = [0.0 0.0; 0.0 0.0]
bubble = bubble_point(
    423.15, [0.5, 0.5],
    [1.0, 2.0020], [3.7039, 3.6184],
    [150.03, 208.11], [16.0425, 44.0956], kij
)
```

The bubble calculation solves liquid/vapor fugacity equality and reports
`converged=false` when no distinct two-phase solution can be established.

Inputs are checked for dimensions, positivity, composition validity, symmetric
`kij`, and a zero interaction-matrix diagonal.
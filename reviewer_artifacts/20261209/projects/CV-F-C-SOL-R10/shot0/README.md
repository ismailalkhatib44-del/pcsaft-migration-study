# PCSAFT.jl

A self-contained Julia implementation of the original Gross-Sadowski
non-associating PC-SAFT equation of state. It supports pure fluids and binary
mixtures with explicit component parameters and symmetric binary interaction
parameters.

The project uses only Julia Base. External units are K, Pa, mol/m3, kg/m3,
J/mol, and J/(mol K). Segment diameters are supplied in angstrom. The constants
are `R = 8.31446261815324 J/(mol K)` and
`N_A = 6.02214076e23 mol^-1`.

## Loading

```julia
include("src/PCSAFT.jl")
using .PCSAFT
```

## Homogeneous state

```julia
state = evaluate_state(
    298.15, 1.0e6,
    [1.0],                 # mole fractions
    [1.0],                 # segment numbers
    [3.7039],              # sigma, angstrom
    [150.03],              # epsilon/k, K
    [16.0425],             # molar mass, g/mol
    zeros(1, 1),           # kij
    "stable",              # stable, vapor, or liquid
)
```

The result contains molar and mass density, `Z`, residual Helmholtz energy,
residual enthalpy, residual entropy, fugacity coefficients, and a convergence
flag. Residual entropy follows the pressure-temperature convention of Appendix
A.48 in Gross and Sadowski.

## Fixed-density pressure

```julia
p = evaluate_pressure(
    298.15, 411.0, [1.0], [1.0], [3.7039], [150.03], zeros(1, 1)
)
```

## Binary bubble point

```julia
bp = bubble_point(
    300.0,
    [0.5, 0.5],
    [1.0, 2.0020],
    [3.7039, 3.6184],
    [150.03, 208.11],
    [16.0425, 44.0956],
    zeros(2, 2),
)
```

`bubble_point` reports failure with `converged=false` when no distinct
liquid-vapor solution can be established.

Run `PCSAFT.selfcheck()` for a methane reference-state check. Inputs are
dimension-checked; invalid compositions, nonpositive thermodynamic variables,
non-symmetric `kij`, and packing fractions beyond the physical limit raise
clear errors.
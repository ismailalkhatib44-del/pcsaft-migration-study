# PCSAFT.jl

A self-contained implementation of the non-associating
Gross–Sadowski PC-SAFT equation of state for pure fluids and binary
mixtures. The project uses only Julia Base.

Inputs are explicit component parameters:

- segment number `m`
- segment diameter `sigma_A` in angstrom
- segment energy `epsilon_K = epsilon/k` in kelvin
- molar mass in g/mol
- symmetric, zero-diagonal binary interaction matrix `kij`

External thermodynamic units are K, Pa, mol/m³, kg/m³, J/mol, and
J/(mol K). The implementation uses
`R = 8.31446261815324 J/(mol K)` and
`N_A = 6.02214076e23 mol^-1`.

## Loading

```julia
include("src/PCSAFT.jl")
using .PCSAFT
```

## Fixed-density pressure

```julia
result = evaluate_pressure(
    298.15,
    400.0,
    [1.0],
    [1.0],
    [3.7039],
    [150.03],
    zeros(1, 1)
)
```

The result contains `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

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
    "stable"
)
```

The phase selector may be `"stable"`, `"vapor"`, or `"liquid"`.
Returned properties include molar density, compressibility factor,
residual Helmholtz energy, residual enthalpy, residual entropy,
fugacity coefficients, their logarithms, and convergence status.

`Sres_J_mol_K` follows the fixed-volume residual-entropy convention

`Sres/R = -T*(∂a_res/∂T)_rho - a_res`.

## Binary bubble point

```julia
bubble = bubble_point(
    230.0,
    [0.5, 0.5],
    [1.0, 2.0020],
    [3.7039, 3.6184],
    [150.03, 208.11],
    [16.0425, 44.0956],
    zeros(2, 2)
)
```

The result contains bubble pressure, normalized vapor composition,
liquid and vapor molar densities, and convergence status.

Bubble calculations impose equality of component fugacities. Multiple
vapor-composition initializations are attempted, with a bracketed
binary-composition solve used when successive substitution is not
contractive. Density roots are searched strictly inside the physical
packing-fraction interval.
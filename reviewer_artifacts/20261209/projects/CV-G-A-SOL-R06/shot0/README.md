# PCSAFT.jl

A self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT equation of state for pure fluids and binary mixtures.

The implementation uses only Julia Base. External units are K, Pa, mol/m3,
kg/m3, J/mol, and J/(mol K). Segment diameters are the sole exception and are
supplied in angstrom. Energy parameters are epsilon/k in kelvin.

Constants are:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol^-1`
- maximum accepted packing fraction: `0.7404`

## Loading

```julia
include("src/PCSAFT.jl")
using .PCSAFT
```

## Fixed-density pressure

```julia
m = [1.0]
sigma = [3.7039]
epsilon = [150.03]
kij = zeros(1, 1)

p = evaluate_pressure(
    298.15, 411.07, [1.0], m, sigma, epsilon, kij
)
```

The result contains `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

## Homogeneous state

```julia
state = evaluate_state(
    298.15, 1.0e6, [1.0],
    m, sigma, epsilon, [16.0425], kij, "stable"
)
```

The phase selector may be `"stable"`, `"vapor"`, or `"liquid"`. The result
contains molar and mass density, compressibility factor, residual Helmholtz
energy, residual enthalpy, residual entropy, fugacity coefficients, their
logarithms, and a convergence flag.

## Binary bubble point

```julia
m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.03]
mw = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

bubble = bubble_point(
    110.0, [0.5, 0.5], m, sigma, epsilon, mw, kij
)
```

The bubble result contains pressure, normalized vapor composition, both phase
densities, and `converged`.

Inputs are checked for consistent dimensions, finite positive physical
parameters, valid compositions, and symmetric zero-diagonal interaction
matrices. Association and polar contributions are intentionally outside the
project scope.
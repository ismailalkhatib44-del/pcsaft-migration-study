# PCSAFTModern

A self-contained Julia implementation of the non-associating Gross–Sadowski
(2001) PC-SAFT equation of state for pure fluids and binary mixtures.

The external unit convention is K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K).
The `sigma_A` input is in ångström, `epsilon_K` is ε/k in kelvin, and molar
mass is supplied in g/mol. The implementation uses
`R = 8.31446261815324 J/(mol K)` and the exact SI Avogadro constant
`N_A = 6.02214076e23 mol⁻¹`.

Association and polar contributions are outside the model.

## Loading

```julia
include("src/PCSAFTModern.jl")
using .PCSAFTModern
```

## Homogeneous state

```julia
m = [1.0]
sigma = [3.7039]
epsilon = [150.03]
mass = [16.0425]
kij = zeros(1, 1)

s = evaluate_state(
    298.15, 1.0e6, [1.0], m, sigma, epsilon, mass, kij, "stable"
)
```

The phase selector may be `"stable"`, `"vapor"`, or `"liquid"`. The result
contains molar density, compressibility factor, residual Helmholtz energy,
residual enthalpy, residual entropy, fugacity coefficients, and a convergence
flag. The reported residual entropy follows the fixed-volume residual
definition obtained directly from the temperature derivative of residual
Helmholtz energy. Vapor and liquid selectors choose the lowest and highest
mechanically stable density roots. The stable selector minimizes residual
Gibbs energy among those roots.

## Fixed-density pressure

```julia
p = evaluate_pressure(
    298.15, 411.0, [1.0], m, sigma, epsilon, kij
)
```

## Binary bubble point

```julia
m = [1.0, 2.0020]
sigma = [3.7039, 3.6184]
epsilon = [150.03, 208.11]
mass = [16.0425, 44.0956]
kij = zeros(2, 2)

b = bubble_point(
    300.0, [0.5, 0.5], m, sigma, epsilon, mass, kij
)
```

Compositions must be finite, nonnegative, and sum to one within `1e-6`.
`kij` must be symmetric with a zero diagonal. Invalid inputs raise a clear
exception; numerical failures return `converged=false`.
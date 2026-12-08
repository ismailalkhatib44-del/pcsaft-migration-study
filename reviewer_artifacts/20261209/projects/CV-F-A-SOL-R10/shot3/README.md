# PCSAFT

A self-contained Julia implementation of the Gross–Sadowski (2001)
non-associating perturbed-chain SAFT equation of state. It supports pure
fluids and binary mixtures using explicit component parameters and symmetric
binary interaction parameters.

Only Julia Base is used. External units are kelvin, pascal, mol/m³, kg/m³,
joule/mol, and joule/(mol K). Segment diameters are supplied in angstrom and
energy parameters as `epsilon/k` in kelvin.

Constants:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol⁻¹`

The residual entropy convention is

`Sres/R = -T*(∂ares/∂T)_rho,x - ares`.

## Loading

```julia
include("src/PCSAFT.jl")
using .PCSAFT
```

The evaluator entry points are declared in `submission.toml`.

## Homogeneous state

```julia
m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.03]
mass = [28.0134, 16.0425]
x = [0.5, 0.5]
kij = [0.0 0.03; 0.03 0.0]

state = evaluate_state(
    298.15, 2.0e6, x, m, sigma, epsilon, mass, kij, "stable"
)
```

The returned state includes molar and mass density, compressibility factor,
residual Helmholtz energy, residual enthalpy, residual entropy, fugacity
coefficients, logarithmic fugacity coefficients, and a convergence flag.
The phase selector may be `"stable"`, `"vapor"`, or `"liquid"`.

## Fixed-density pressure

```julia
result = evaluate_pressure(
    298.15, 1000.0, x, m, sigma, epsilon, kij
)
```

This returns pressure, compressibility factor, residual Helmholtz energy, and
a convergence flag.

## Binary bubble point

```julia
bubble = bubble_point(
    110.0, [0.5, 0.5], m, sigma, epsilon, mass, kij
)
```

Bubble calculations solve liquid and vapor density roots separately. Vapor
composition is first determined by damped successive substitution. A
safeguarded scalar fugacity-ratio solve is used when that fixed-point
iteration is poorly conditioned. The outer pressure solve uses logarithmic
bracketing and bisection and does not bridge intervals lacking distinct
liquid and vapor roots.

The result contains bubble pressure, normalized vapor composition, liquid
and vapor molar densities, and a convergence flag.

Inputs are checked for dimensions, finite positive physical parameters,
valid compositions, and symmetric zero-diagonal interaction matrices.
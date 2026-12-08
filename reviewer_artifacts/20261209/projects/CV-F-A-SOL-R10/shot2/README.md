# PCSAFT

A self-contained Julia implementation of the Gross–Sadowski (2001)
non-associating perturbed-chain SAFT equation of state. It supports pure
fluids and binary mixtures with explicit component parameters and symmetric
binary interaction parameters.

The implementation uses only Julia Base. External units are kelvin, pascal,
mol/m³, kg/m³, joule/mol, and joule/(mol K). Segment diameters are supplied
in angstrom and energy parameters as `epsilon/k` in kelvin. Constants are
`R = 8.31446261815324 J/(mol K)` and
`N_A = 6.02214076e23 mol^-1`.

The reported residual entropy follows the fixed-density Helmholtz convention
used by the supplied reference data:

`Sres/R = -T*(∂ares/∂T)_rho,x - ares`.

## Loading

```julia
include("src/PCSAFT.jl")
using .PCSAFT
```

The submission manifest is `submission.toml`; its entry file is
`src/PCSAFT.jl`.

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

`state` contains molar and mass density, `Z`, residual Helmholtz energy,
residual enthalpy, residual entropy, fugacity coefficients, their logarithms,
and a convergence flag. Use `"vapor"` or `"liquid"` to select the lowest- or
highest-density pressure root.

## Fixed-density pressure

```julia
result = evaluate_pressure(
    298.15, 1000.0, x, m, sigma, epsilon, kij
)
```

The result contains pressure, compressibility factor, residual Helmholtz
energy, and a convergence flag.

## Binary bubble point

```julia
bubble = bubble_point(
    110.0, [0.5, 0.5], m, sigma, epsilon, mass, kij
)
```

The result contains bubble pressure, normalized vapor composition, liquid and
vapor molar densities, and a convergence flag. Vapor composition iteration
uses safeguarded scalar secant acceleration for binary mixtures, while the
outer bubble-pressure calculation uses logarithmic bracketing and bisection.

Inputs are validated for dimensions, finite positive physical parameters,
composition, and symmetric zero-diagonal `kij`. Density roots are solved in
packing-fraction space. Fugacities are obtained from the composition
derivative of the residual Helmholtz energy at constant volume, and bubble
points enforce component fugacity equality in distinct liquid and vapor
roots.
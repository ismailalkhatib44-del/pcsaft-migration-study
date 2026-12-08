# ScientificPCSAFT

A self-contained Julia implementation of the original Gross–Sadowski
non-associating PC-SAFT equation of state. It supports pure fluids and
mixtures through explicit component parameters and symmetric binary
interaction parameters.

The implementation uses only Julia Base. External units are kelvin,
pascal, mol/m³, joule/mol, and joule/(mol K). Segment diameters are the
single exception and are supplied in angstrom. Constants are
`R = 8.31446261815324 J/(mol K)` and
`N_A = 6.02214076e23 mol^-1`.

## Loading

```julia
include("src/ScientificPCSAFT.jl")
using .ScientificPCSAFT
```

## Homogeneous state

```julia
T = 298.15
P = 2.0e6
x = [0.5, 0.5]
m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.03]
Mw = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

s = evaluate_state(T, P, x, m, sigma, epsilon, Mw, kij, "stable")
```

The result contains molar density, compressibility factor, residual
Helmholtz energy, residual enthalpy, residual entropy, fugacity
coefficients, their logarithms, and a convergence flag. `"vapor"` and
`"liquid"` request the lowest- and highest-density roots respectively;
`"stable"` selects the root with the lowest molar Gibbs criterion.

## Fixed-density pressure

```julia
p = evaluate_pressure(T, 800.0, x, m, sigma, epsilon, kij)
```

This returns pressure, compressibility factor, residual Helmholtz
energy, and a convergence flag.

## Binary bubble point

```julia
b = bubble_point(110.0, [0.5, 0.5], m, sigma, epsilon, Mw, kij)
```

The result contains bubble pressure, normalized vapor composition, both
phase densities, and a convergence flag.

Inputs are checked for dimensional consistency, finite positive
thermodynamic variables, valid compositions, and a symmetric `kij`
matrix with zero diagonal. Association and polar contributions are
intentionally outside scope.

The implementation was self-reviewed against the equations in Appendix
A of Gross and Sadowski (2001): hard-chain and dispersion Helmholtz
terms, analytical pressure derivative, density-root selection,
constant-volume numerical chemical-potential derivatives, and
constant-density temperature derivatives. The bundled usage parameters
cover both pure and binary calculations.
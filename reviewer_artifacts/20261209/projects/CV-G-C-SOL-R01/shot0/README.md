# PCSAFT.jl

A self-contained Julia implementation of the original non-associating
Gross–Sadowski (2001) perturbed-chain SAFT equation of state. It supports
pure fluids and binary mixtures using explicit component parameters.

The implementation uses only Julia Base and follows SI units externally:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- mass density: kg/m³
- residual energies: J/mol
- residual entropy: J/(mol K)
- `sigma_A`: angstrom
- `epsilon_K`: epsilon/k in K
- molar mass input: g/mol

The gas constant is `8.31446261815324 J/(mol K)`, and the exact Avogadro
constant `6.02214076e23 mol^-1` is used for density conversion.

## Loading

```julia
include("src/PCSAFT.jl")
using .PCSAFT
```

## Pure-fluid state

```julia
T = 298.15
P = 1.0e6
x = [1.0]
m = [1.0]
sigma = [3.7039]
epsilon = [150.03]
molar_mass = [16.0425]
kij = zeros(1, 1)

state = evaluate_state(
    T, P, x, m, sigma, epsilon, molar_mass, kij, "stable"
)
```

The phase selector may be `"stable"`, `"vapor"`, or `"liquid"`. The result
contains molar and mass density, compressibility factor, residual Helmholtz
energy, residual enthalpy, residual entropy, fugacity coefficients, and a
`converged` flag.

## Fixed-density pressure

```julia
result = evaluate_pressure(
    298.15, 400.0, x, m, sigma, epsilon, kij
)
```

## Binary bubble point

```julia
x = [0.5, 0.5]
m = [1.0, 2.0020]
sigma = [3.7039, 3.6184]
epsilon = [150.03, 208.11]
molar_mass = [16.0425, 44.0956]
kij = zeros(2, 2)

bubble = bubble_point(
    250.0, x, m, sigma, epsilon, molar_mass, kij
)
```

Compositions are sum-normalized. Invalid dimensions, nonpositive state
variables, negative compositions, nonsymmetric interaction matrices, and
nonzero `kij` diagonals raise clear errors. Numerical failures are reported
with `converged=false`.

The implementation follows equations A.3–A.31 and A.46–A.50 of Gross and
Sadowski, *Ind. Eng. Chem. Res.* **40** (2001), 1244–1260. Density roots are
bracketed over the physical packing-fraction interval; stable-root selection
uses residual Gibbs energy. Fugacity coefficients are obtained by a
fixed-volume derivative of the residual Helmholtz energy. Temperature
derivatives for caloric properties use centered finite differences.

The manifest is `submission.toml`, and the evaluator entry file is
`src/PCSAFT.jl`. The implementation was self-reviewed against the supplied
Gross equations, constants, units, pure/mixture parameter fixtures, and
required interface fields.
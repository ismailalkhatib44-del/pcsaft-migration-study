# PCSAFT.jl

A self-contained Julia implementation of the non-associating Gross–Sadowski
(2001) perturbed-chain SAFT equation of state for pure fluids and mixtures.
Only Julia Base is used.

## Conventions

Inputs and outputs use SI units except `sigma_A`, which is in angstrom:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- energy: J/mol
- entropy: J/(mol K)
- molar mass input: g/mol
- `epsilon_K`: epsilon divided by Boltzmann's constant, in K

The implementation uses `R = 8.31446261815324 J/(mol K)`,
`k_B = 1.380649e-23 J/K`, and `N_A = R/k_B`. Association and polar
contributions are intentionally excluded.

`Sres_J_mol_K` uses the fixed-density residual Helmholtz convention
`-R*(a_res + T*(∂a_res/∂T)_rho,x)`, matching the supplied reference results.

## Loading

```julia
include("src/PCSAFT.jl")
using .PCSAFT
```

## Example

```julia
T = 298.15
P = 1.0e6
x = [1.0]
m = [1.0]
sigma = [3.7039]
epsilon = [150.03]
mass = [16.043]
kij = zeros(1, 1)

state = evaluate_state(
    T, P, x, m, sigma, epsilon, mass, kij, "stable"
)

fixed_density = evaluate_pressure(
    T, 411.0, x, m, sigma, epsilon, kij
)
```

Binary bubble point:

```julia
x = [0.4, 0.6]
m = [1.0, 2.0020]
sigma = [3.7039, 3.6184]
epsilon = [150.03, 208.11]
mass = [16.043, 44.096]
kij = zeros(2, 2)

bubble = bubble_point(
    250.0, x, m, sigma, epsilon, mass, kij
)
```

`evaluate_state` reports residual Helmholtz energy, enthalpy, entropy,
fugacity coefficients, density, and compressibility factor. Density roots
are enumerated over the physical packing-fraction interval; `"vapor"` and
`"liquid"` select the lowest and highest roots, while `"stable"` selects the
root with the lowest residual Gibbs departure.

The implementation was self-reviewed against the equations and constants in
Gross and Sadowski (2001), including hard-chain, dispersion, one-fluid
mixing, pressure, caloric-property, and fugacity definitions. Input
dimensions, positivity, composition, and symmetric zero-diagonal `kij`
requirements are checked explicitly. Numerical solvers return
`converged=false` when they cannot establish a valid state.
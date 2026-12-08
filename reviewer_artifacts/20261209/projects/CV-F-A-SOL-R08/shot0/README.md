# PCSAFT.jl

A self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT equation of state. It supports explicit pure-fluid and mixture
parameters, homogeneous states, fixed-density pressure calculations, fugacity
coefficients, and binary isothermal bubble points.

Only Julia standard functionality is used.

## Conventions

External units are:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- molar energy: J/mol
- molar entropy: J/(mol K)
- molar mass input: g/mol
- `sigma_A`: angstrom

`epsilon_K` means epsilon divided by Boltzmann's constant, in kelvin.
`kij` is a symmetric matrix with a zero diagonal. Inputs are normalized
internally after rejecting negative or zero-sum compositions.

Constants are `R = 8.31446261815324 J/(mol K)` and the exact SI Avogadro
constant `N_A = 6.02214076e23 mol^-1`.

The returned `Sres_J_mol_K` is the fixed-density residual entropy convention
used by the supplied public reference results. Association and polar
contributions are intentionally outside the project scope.

## Loading

```julia
include("src/PCSAFT.jl")
using .PCSAFT
```

## Pure-fluid state

```julia
x = [1.0]
m = [1.0]
sigma = [3.7039]
epsilon = [150.03]
mw = [16.0425]
kij = zeros(1, 1)

state = evaluate_state(
    298.15, 1.0e6, x, m, sigma, epsilon, mw, kij, "stable"
)
```

The phase selector may be `"stable"`, `"vapor"`, or `"liquid"`. The result
contains molar and mass density, `Z`, residual Helmholtz energy, residual
enthalpy, residual entropy, `phi`, `lnphi`, and `converged`.

## Fixed-density pressure

```julia
result = evaluate_pressure(
    298.15, 411.07, x, m, sigma, epsilon, kij
)
```

## Binary bubble point

```julia
x = [0.5, 0.5]
m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.03]
mw = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

bubble = bubble_point(110.0, x, m, sigma, epsilon, mw, kij)
```

Bubble calculations enforce equality of component fugacities using separate
liquid and vapor density roots. Failure to locate a physical solution is
reported with `converged = false` and `NaN` numerical fields.

The implementation follows the paper's Appendix A Helmholtz formulation,
BMCSL hard-sphere reference, hard-chain term, Gross–Sadowski dispersion
polynomials, Lorentz–Berthelot combining rules, and density-dependent
compressibility expressions. Fugacity coefficients are obtained from
thermodynamically consistent fixed-volume derivatives of the residual
Helmholtz energy.
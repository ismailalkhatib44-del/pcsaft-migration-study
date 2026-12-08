# PCSAFT.jl

A self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT equation of state for pure fluids and binary mixtures.

The implementation uses only Julia Base. It supports explicit component
parameters, Lorentz–Berthelot combining rules, symmetric binary interaction
parameters, homogeneous-state calculations, fixed-density pressure
calculations, residual fugacity coefficients, and binary isothermal bubble
points.

## Conventions

External units are:

- temperature: K
- pressure: Pa
- molar density: mol/m3
- residual Helmholtz and enthalpy: J/mol
- residual entropy: J/(mol K)
- molar mass input: g/mol
- `sigma_A`: angstrom
- `epsilon_K`: epsilon divided by Boltzmann's constant, in K

Constants are `R = 8.31446261815324 J/(mol K)` and
`N_A = 6.02214076e23 mol^-1`. Association and polar contributions are not
included.

Component arrays use the same order. Compositions are normalized internally.
`kij` must be symmetric with a zero diagonal.

## Loading

```julia
include("src/PCSAFT.jl")
using .PCSAFT
```

## Fixed-density pressure

```julia
T = 298.15
rho = 411.0
x = [1.0]
m = [1.0]
sigma = [3.7039]
epsilon = [150.03]
kij = zeros(1, 1)

result = evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)
```

The result contains `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

## Homogeneous state

```julia
state = evaluate_state(
    298.15, 1.0e6,
    [1.0],
    [1.0],
    [3.7039],
    [150.03],
    [16.0425],
    zeros(1, 1),
    "stable"
)
```

The phase selector may be `"stable"`, `"vapor"`, or `"liquid"`. The result
contains molar density, compressibility factor, residual Helmholtz energy,
residual enthalpy, residual entropy, `lnphi`, `phi`, and `converged`.

For subcritical conditions, vapor and liquid selectors choose the lowest- and
highest-density roots. The stable selector chooses the root with the lowest
residual Gibbs energy at the specified temperature, pressure, and
composition.

## Binary bubble point

```julia
kij = [0.0 0.0; 0.0 0.0]

bubble = bubble_point(
    423.15,
    [0.5, 0.5],
    [1.0, 2.0020],
    [3.7039, 3.6184],
    [150.03, 208.11],
    [16.0425, 44.0956],
    kij
)
```

The result contains `P_Pa`, normalized `y_vapor`,
`rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`. A false convergence
flag indicates that no separated liquid/vapor solution was established.

## Numerical behavior

Density roots are bracketed across the physical packing-fraction interval and
refined by bisection. Residual caloric properties use a centered
constant-density temperature derivative of the Helmholtz energy. Fugacity
coefficients use constant-volume mole-number derivatives of total residual
Helmholtz energy. Bubble calculations combine fugacity iteration with a
log-pressure bracket.

Input dimensions, temperature, pressure, density, compositions, component
parameters, and `kij` symmetry are validated. States outside the physical
packing-fraction domain are reported with `converged = false`.

The implementation equations and universal dispersion coefficients follow
Gross and Sadowski, *Industrial & Engineering Chemistry Research* 40 (2001),
1244–1260, especially Appendix A. The implementation was self-reviewed against
the supplied pure-fluid and binary-state conventions, including the required
distinction between `Z` and `Z - 1`.
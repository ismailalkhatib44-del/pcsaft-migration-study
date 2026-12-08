# PCSAFT.jl

A self-contained implementation of the non-associating Gross–Sadowski
PC-SAFT equation of state for pure fluids and binary mixtures. It uses only
Julia Base and accepts explicit component parameters; it contains no
compound-name lookup or case-specific results.

## Units and constants

Inputs and outputs use SI units except for `sigma_A`, which is supplied in
angstrom.

- Temperature: K
- Pressure: Pa
- Molar density: mol/m³
- Residual Helmholtz energy and enthalpy: J/mol
- Residual entropy: J/(mol K)
- Molar mass input: g/mol
- `epsilon_K`: epsilon divided by Boltzmann's constant, in K
- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol⁻¹`
- `1 m³ = 10³⁰ Å³`

`Sres_J_mol_K` is the fixed-`(T,V)` residual entropy used in the supplied
reference results. The pressure-coordinate convention in equation A.48 of
Gross and Sadowski is obtained by adding `R*log(Z)`.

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
    298.15,       # K
    411.0,        # mol/m³
    [1.0],
    m,
    sigma,
    epsilon,
    kij
)
```

The result contains `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

## Homogeneous state

```julia
state = evaluate_state(
    298.15,       # K
    1.0e6,        # Pa
    [1.0],
    [1.0],
    [3.7039],
    [150.03],
    [16.0425],    # g/mol
    zeros(1, 1),
    "stable"
)
```

The phase selector is `"stable"`, `"vapor"`, or `"liquid"`. The result
contains `rho_mol_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`,
`Sres_J_mol_K`, `lnphi`, and `converged`. Stable-root selection minimizes
the residual Gibbs departure among all discovered density roots.

## Binary bubble point

```julia
m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.03]
mw = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

bubble = bubble_point(
    150.0,
    [0.5, 0.5],
    m,
    sigma,
    epsilon,
    mw,
    kij
)
```

The result contains `P_Pa`, normalized `y_vapor`,
`rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`.

Compositions are normalized after validation. `kij` must be finite,
symmetric, and have a zero diagonal. Invalid dimensions, nonpositive
thermodynamic inputs, and invalid parameters raise clear exceptions.
Numerical root or phase-equilibrium failures retain the required output
fields and report `converged=false`.
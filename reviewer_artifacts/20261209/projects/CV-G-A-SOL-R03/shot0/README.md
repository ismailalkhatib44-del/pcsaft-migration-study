# PCSAFT.jl

A self-contained Julia implementation of the non-associating
Gross–Sadowski (2001) perturbed-chain SAFT equation of state.

The implementation supports pure fluids and mixtures using explicit
component parameters. It includes fixed-density pressure calculations,
homogeneous density-root selection, residual caloric properties,
fugacity coefficients, and binary isothermal bubble points.

Only Julia standard libraries are used.

## Units and conventions

External quantities use:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- molar energy: J/mol
- molar entropy: J/(mol K)
- molar mass: g/mol
- `sigma_A`: angstrom
- `epsilon_K`: epsilon divided by Boltzmann's constant, in K

The gas constant is exactly `8.31446261815324 J/(mol K)`. Number-density
conversion uses the exact SI Avogadro constant `6.02214076e23 mol^-1`.

The model is limited to non-associating, nonpolar PC-SAFT. Association
and explicit polar contributions are not included.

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
x = [1.0]
kij = zeros(1, 1)

result = evaluate_pressure(
    298.15, 411.0, x, m, sigma, epsilon, kij
)

result.P_Pa
result.Z
result.Ares_J_mol
```

## Homogeneous state

```julia
result = evaluate_state(
    298.15,          # K
    1.0e6,           # Pa
    [1.0],
    [1.0],
    [3.7039],
    [150.03],
    [16.0425],       # g/mol
    zeros(1, 1),
    "stable"
)

result.rho_mol_m3
result.Z
result.phi
result.Ares_J_mol
result.Hres_J_mol
result.Sres_J_mol_K
result.converged
```

The phase selector may be `"vapor"`, `"liquid"`, or `"stable"`.
The stable selector compares residual Gibbs energies of mechanically
stable density roots.

## Binary bubble point

```julia
m = [1.0, 2.002]
sigma = [3.7039, 3.6184]
epsilon = [150.03, 208.11]
mw = [16.0425, 44.0956]
kij = [0.0 0.0; 0.0 0.0]

bubble = bubble_point(
    230.0, [0.5, 0.5], m, sigma, epsilon, mw, kij
)

bubble.P_Pa
bubble.y_vapor
bubble.rho_liquid_mol_m3
bubble.rho_vapor_mol_m3
bubble.converged
```

Inputs are dimension-checked, compositions are sum-normalized, and
nonpositive thermodynamic inputs are rejected. Failed nonlinear
calculations return `converged = false` rather than presenting a failed
iterate as a valid result.

The implementation follows equations A.3–A.31 and A.46–A.50 of Gross
and Sadowski, including the inverse in the corrected equation A.11.
Pressure and Helmholtz expressions were cross-checked for consistent
zero-density limits, pure/mixture dimensions, symmetric combining
rules, and thermodynamic fugacity and caloric derivative conventions.
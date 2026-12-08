# PCSAFT.jl

A self-contained Julia implementation of the original Gross–Sadowski
non-associating PC-SAFT equation of state. It supports arbitrary explicit
parameters for pure fluids and mixtures. Association and polar contributions
are intentionally outside scope.

## Conventions

Inputs use K, Pa, mol/m³, g/mol, and angstrom for `sigma_A`. Outputs use Pa,
mol/m³, J/mol, and J/(mol K). `epsilon_K` means epsilon divided by Boltzmann's
constant in kelvin.

The implementation uses:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol^-1`
- Lorentz–Berthelot combining rules
- `epsilon_ij = sqrt(epsilon_i*epsilon_j)*(1-kij)`
- the 2001 universal PC-SAFT dispersion coefficients
- the residual entropy convention at the same temperature and pressure,
  including `R*log(Z)`

Pressure is obtained from the density derivative of residual Helmholtz energy.
Residual enthalpy and entropy use its temperature derivative. Fugacity
coefficients use numerical partial molar residual Helmholtz energies, preserving
thermodynamic consistency without compound-specific cases.

## Loading and use

```julia
include("src/PCSAFT.jl")
using .PCSAFT

T = 298.15
rho = 400.0
x = [1.0]
m = [1.0]
sigma = [3.7039]
epsilon = [150.03]
kij = zeros(1, 1)

p = evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)

s = evaluate_state(
    T, 1.0e6, x, m, sigma, epsilon, [16.043], kij, "stable"
)
```

For a binary bubble point:

```julia
b = bubble_point(
    423.15,
    [0.5, 0.5],
    [1.0, 2.0020],
    [3.7039, 3.6184],
    [150.03, 208.11],
    [16.043, 44.096],
    zeros(2, 2)
)
```

`evaluate_state` accepts `"stable"`, `"vapor"`, or `"liquid"`. Vapor and liquid
select the lowest- and highest-density roots. Stable selection compares molar
Gibbs energies of all discovered roots. Failed root or phase-equilibrium
calculations return `converged=false` and nonphysical output fields as `NaN`.

The included tests check loading, the ideal-density limit, pressure/state
round-tripping, required output fields, and input rejection.
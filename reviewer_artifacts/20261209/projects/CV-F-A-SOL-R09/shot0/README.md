# PCSAFT.jl

A self-contained Julia implementation of the non-associating
Gross–Sadowski (2001) perturbed-chain SAFT equation of state. It supports
pure fluids and binary mixtures using explicit component parameters.

The implementation includes:

- hard-chain and dispersion Helmholtz contributions;
- Lorentz–Berthelot combining rules with symmetric `kij`;
- pressure, density-root, residual caloric, and fugacity calculations;
- stable, vapor, and liquid root selection;
- isothermal binary bubble-point calculations.

Only Julia Base is used.

## Units and conventions

Inputs and outputs use SI units except for `sigma_A`, which is in angstrom,
and `epsilon_K`, which is epsilon divided by Boltzmann's constant in kelvin.
Molar masses are supplied in g/mol. The constants are
`R = 8.31446261815324 J/(mol K)` and the exact SI Avogadro constant
`N_A = 6.02214076e23 mol^-1`.

Residual properties follow the paper's Helmholtz convention:

- `Ares_J_mol = R*T*alpha_res`;
- `Hres_J_mol = R*T*(-T*d(alpha_res)/dT + Z - 1)`;
- `Sres_J_mol_K = R*(-T*d(alpha_res)/dT - alpha_res)`.

Association and polar contributions are intentionally outside scope.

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

p = evaluate_pressure(298.15, 411.0, x, m, sigma, epsilon, kij)
```

## Homogeneous state

```julia
mw = [16.0425]
state = evaluate_state(
    298.15, 1.0e6, x, m, sigma, epsilon, mw, kij, "stable"
)

state.rho_mol_m3
state.Z
state.Ares_J_mol
state.Hres_J_mol
state.Sres_J_mol_K
state.phi
```

For subcritical states, use `"vapor"` for the lowest-density root or
`"liquid"` for the highest-density root. `"stable"` compares residual
Gibbs energies among the available roots.

## Binary bubble point

```julia
m = [1.0, 2.0020]
sigma = [3.7039, 3.6184]
epsilon = [150.03, 208.11]
mw = [16.0425, 44.0956]
x = [0.5, 0.5]
kij = [0.0 0.0; 0.0 0.0]

bubble = bubble_point(230.0, x, m, sigma, epsilon, mw, kij)
bubble.P_Pa
bubble.y_vapor
bubble.rho_liquid_mol_m3
bubble.rho_vapor_mol_m3
```

All compositions are sum-normalized. Invalid dimensions, temperatures,
pressures, compositions, parameters, or interaction matrices raise an
`ArgumentError`. Numerical failures are reported with `converged=false`.
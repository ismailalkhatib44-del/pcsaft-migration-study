# PCSAFT

A self-contained Julia implementation of the 2001 Gross–Sadowski
non-associating perturbed-chain SAFT equation of state. It supports
one- and two-component homogeneous states and isothermal binary bubble
points. Association and polar contributions are intentionally outside
scope.

## Units and constants

Inputs and outputs use K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K).
`epsilon_K` is epsilon divided by Boltzmann's constant, in kelvin.
`sigma_A` is the sole non-SI input and is in ångström.

The implementation uses:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol^-1`
- `1 Å = 1e-10 m`

Returned `Z` is the full compressibility factor, not `Z - 1`.
`Sres_J_mol_K` is the fixed-density residual entropy obtained from the
temperature derivative of residual Helmholtz energy. This is the
convention represented by the supplied reference results.

## Loading

```julia
include("src/PCSAFT.jl")
using .PCSAFT
```

No non-standard Julia packages are required.

## Pure-fluid state

```julia
state = evaluate_state(
    298.15, 1.0e6,
    [1.0],
    [1.0],
    [3.7039],
    [150.03],
    [16.0425],
    zeros(1, 1),
    "stable",
)
```

The result contains `rho_mol_m3`, `mass_density_kg_m3`, `Z`,
`Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`, `phi`, `lnphi`, and
`converged`. Use `"vapor"` or `"liquid"` to select the lowest- or
highest-density pressure root.

## Fixed-density pressure

```julia
result = evaluate_pressure(
    298.15, 1000.0,
    [1.0], [1.0], [3.7039], [150.03], zeros(1, 1),
)
```

The result contains `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

## Binary mixture and bubble point

```julia
x = [0.5, 0.5]
m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.03]
mass = [28.0134, 16.0425]
kij = [0.0 0.030; 0.030 0.0]

state = evaluate_state(
    298.15, 2.0e6, x, m, sigma, epsilon, mass, kij, "stable",
)

bubble = bubble_point(
    180.0, x, m, sigma, epsilon, mass, kij,
)
```

A successful bubble result contains `P_Pa`, normalized `y_vapor`,
`rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged=true`.

Compositions must be nonnegative and normalized. `kij` must be a
finite symmetric matrix with a zero diagonal. Invalid inputs raise a
clear exception; numerical failures return `converged=false`.
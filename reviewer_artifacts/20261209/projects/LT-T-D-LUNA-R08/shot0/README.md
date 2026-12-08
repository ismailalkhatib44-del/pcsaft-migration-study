# TitanPCSAFT

A self-contained Julia implementation of the non-associating Perturbed-Chain Statistical Associating Fluid Theory equation of state.

The implementation follows the Gross–Sadowski PC-SAFT formulation supplied with this project. Association and polar-interaction terms are intentionally outside scope.

## Units

External inputs and outputs use:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- mass density: kg/m³
- molar mass: g/mol
- residual Helmholtz energy: J/mol
- residual enthalpy: J/mol
- residual entropy: J/(mol K)
- segment diameter: Å
- segment energy parameter `epsilon/k`: K

The gas constant is

`R = 8.31446261815324 J/(mol K)`.

The implementation uses the exact SI Avogadro constant

`N_A = 6.02214076e23 mol⁻¹`

for conversion between molecular number density expressed in Å⁻³ and molar density.

## Public API

```julia
include("src/TitanPCSAFT.jl")
using .TitanPCSAFT

T = 298.15
P = 1.0e6
x = [1.0]
m = [1.2414]
sigma = [3.2992]
epsilon = [89.223]
M = [28.0134]
kij = zeros(1, 1)

state = evaluate_state(
    T, P, x, m, sigma, epsilon, M, kij, "stable"
)

pressure = evaluate_pressure(
    T, 404.64, x, m, sigma, epsilon, kij
)
```

For a binary bubble point:

```julia
x_liquid = [0.5, 0.5]
m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.030]
M = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

bubble = bubble_point(
    110.0, x_liquid, m, sigma, epsilon, M, kij
)
```

## Returned values

`evaluate_state` returns a named tuple containing:

- `rho_mol_m3`
- `rho_mass_kg_m3`
- `Z`
- `Ares_J_mol`
- `Hres_J_mol`
- `Sres_J_mol_K`
- `lnphi`
- `phi`
- `mu_res_J_mol`
- `eta`
- `converged`

The `phase` argument may be `"stable"`, `"vapor"`, or `"liquid"`. Vapor selects the lowest-density physical root, liquid selects the highest-density root, and stable selects the root with the lowest residual Gibbs-energy criterion.

`evaluate_pressure` returns `P_Pa`, `Z`, `Ares_J_mol`, `rho_mol_m3`, `eta`, and `converged`.

`bubble_point` returns `P_Pa`, normalized `y_vapor`, liquid and vapor molar densities, and `converged`.

Invalid dimensions, nonpositive thermodynamic inputs, invalid compositions, nonsymmetric interaction matrices, and nonzero interaction diagonals raise clear argument errors. Numerical root failures return `converged = false` with a diagnostic message.
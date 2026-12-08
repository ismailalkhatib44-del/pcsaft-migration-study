# PCSAFT

Self-contained Julia implementation of the non-associating perturbed-chain
SAFT equation of state of Gross and Sadowski (2001).

Only Julia standard-library functionality is used. Association, hydrogen
bonding, and polar contributions are outside the supported scope.

## Units

Inputs use:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- molar mass: g/mol
- `sigma_A`: Å
- `epsilon_K`: epsilon divided by Boltzmann's constant, K
- `kij`: dimensionless symmetric binary interaction matrix

Returned energies are J/mol, entropy is J/(mol K), and mass density is
kg/m³.

The implementation uses

`R = 8.31446261815324 J/(mol K)`

and

`N_A = 6.02214076e23 mol^-1`

for conversion between SI molar density and Å⁻³ molecular density.

## Usage

```julia
include("src/PCSAFT.jl")
using .PCSAFT

T = 298.15
P = 1.0e6

x = [1.0]
m = [1.0]
sigma_A = [3.7039]
epsilon_K = [150.03]
M = [16.0425]
kij = zeros(1, 1)

state = evaluate_state(
    T, P, x, m, sigma_A, epsilon_K, M, kij, "stable"
)

fixed_density = evaluate_pressure(
    T, 400.0, x, m, sigma_A, epsilon_K, kij
)
```

For a binary isothermal bubble point:

```julia
x_liquid = [0.5, 0.5]
m = [1.0, 2.002]
sigma_A = [3.7039, 3.6184]
epsilon_K = [150.03, 208.11]
M = [16.0425, 44.0956]
kij = zeros(2, 2)

result = bubble_point(
    423.15, x_liquid, m, sigma_A, epsilon_K, M, kij
)
```

`evaluate_state` accepts `"stable"`, `"vapor"`, or `"liquid"` and returns
`rho_mol_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`,
`lnphi`, `phi`, and `converged`.

`evaluate_pressure` returns `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

`bubble_point` returns `P_Pa`, normalized `y_vapor`, liquid and vapor
molar densities, and `converged`.

The residual properties exclude the ideal-gas contribution. Invalid input
dimensions, compositions, phases, and interaction matrices raise an
`ArgumentError` or `DimensionMismatch`; numerical failures are reported with
`converged = false`.
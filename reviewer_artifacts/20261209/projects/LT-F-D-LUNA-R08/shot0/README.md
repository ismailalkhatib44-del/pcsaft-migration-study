# PCSAFT

This project provides a self-contained Julia implementation of the non-associating perturbed-chain SAFT equation of state described by Gross and Sadowski.

Only Julia Base functionality is used.

## Interfaces

The submission manifest exposes:

- `evaluate_state`
- `evaluate_pressure`
- `bubble_point`

All component arrays use the same component order. Components are limited to one or two. Compositions must be nonnegative and normalized to sum to one. `kij` must be a symmetric square matrix with a zero diagonal.

External units are:

- temperature: K
- pressure: Pa
- molar density: mol/m^3
- mass density: kg/m^3
- energy: J/mol
- entropy: J/(mol K)
- `sigma_A`: angstrom
- `epsilon_K`: epsilon divided by Boltzmann's constant, K
- molar mass input: g/mol

The implementation uses

```text
R = 8.31446261815324 J/(mol K)
N_A = 6.02214076e23 mol^-1
```

## Example

```julia
using PCSAFT

m = [1.0]
sigma = [3.7039]
epsilon = [150.03]
mass = [16.0425]
x = [1.0]
kij = zeros(1, 1)

state = evaluate_state(
    298.15, 1.0e6, x, m, sigma, epsilon, mass, kij, "stable"
)

pressure = evaluate_pressure(
    298.15, state.rho_mol_m3, x, m, sigma, epsilon, kij
)
```

For a binary bubble calculation:

```julia
m = [1.0, 2.002]
sigma = [3.7039, 3.6184]
epsilon = [150.03, 208.11]
mass = [16.0425, 44.0956]
xliq = [0.5, 0.5]
kij = zeros(2, 2)

bubble = bubble_point(
    423.15, xliq, m, sigma, epsilon, mass, kij
)
```

Unsuccessful numerical calculations return `converged = false` and `NaN` result fields. Invalid dimensions, compositions, units, and component parameters raise `ArgumentError`.
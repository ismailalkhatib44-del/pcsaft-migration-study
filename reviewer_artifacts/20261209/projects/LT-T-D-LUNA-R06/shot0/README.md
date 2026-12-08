# PCSAFT

Self-contained Julia implementation of the non-associating perturbed-chain SAFT equation of state.

The implementation follows Gross and Sadowski (2001). It supports explicit one- and two-component parameters, hard-chain and dispersive contributions, fugacity coefficients, residual caloric properties, density calculation, and binary isothermal bubble points.

No external Julia packages or compound database are required.

## Units

External inputs use:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- molar mass: g/mol
- segment diameter: Å
- segment energy: epsilon/k in K

Outputs use SI units: mol/m³, kg/m³, J/mol, and J/(mol K).

The constants used are:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol⁻¹`
- `1 Å = 1e-10 m`

## Usage

```julia
include("src/PCSAFT.jl")
using .PCSAFT

T = 25.0 + 273.15
P = 20.0e5

x = [0.5, 0.5]
m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.030]
mass = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

state = evaluate_state(
    T, P, x, m, sigma, epsilon, mass, kij, "stable"
)

pressure = evaluate_pressure(
    90.0, 800.0, x, m, sigma, epsilon, kij
)

bubble = bubble_point(
    110.0, [0.3, 0.7], m, sigma, epsilon, mass, kij
)
```

All successful calculations return `converged = true`. Numerical root failures return `converged = false` together with diagnostic fields; invalid input dimensions or values raise `ArgumentError`.

Association, polar interactions, database lookup, solid heat capacities, and transport models are outside the frozen submission scope.
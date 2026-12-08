# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation of state.

Only Julia standard-library functionality is used. External inputs are SI quantities:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- molar mass: g/mol
- segment diameter `sigma_A`: Å
- segment energy `epsilon_K`: ε/k in K

`m`, `sigma_A`, `epsilon_K`, molar masses, and compositions use the same component order. The composition must sum to one. `kij` is a symmetric matrix with zero diagonal.

Example:

```julia
include("src/PCSAFT.jl")
using .PCSAFT

m = [1.0, 2.002]
sigma = [3.7039, 3.6184]
epsilon = [150.03, 208.11]
mass = [16.0425, 44.0956]
kij = [0.0 0.0; 0.0 0.0]

state = evaluate_state(
    300.0, 8.0e6, [0.5, 0.5],
    m, sigma, epsilon, mass, kij, "stable"
)

pressure = evaluate_pressure(
    300.0, 1000.0, [0.5, 0.5],
    m, sigma, epsilon, kij
)

bubble = bubble_point(
    300.0, [0.5, 0.5],
    m, sigma, epsilon, mass, kij
)
```

`evaluate_state` returns density, compressibility factor, residual Helmholtz energy, residual enthalpy, residual entropy, fugacity coefficients, and `converged`.

`evaluate_pressure` evaluates the EOS at a specified molar density.

`bubble_point` solves binary isothermal vapor–liquid fugacity equality and returns pressure, vapor composition, and both phase densities.

The implementation uses the exact contract gas constant

`R = 8.31446261815324 J/(mol K)`

and `NA = 6.02214076e23 mol⁻¹`. Internally, molecular density is converted to Å⁻³ because the PC-SAFT segment diameters are supplied in Å.
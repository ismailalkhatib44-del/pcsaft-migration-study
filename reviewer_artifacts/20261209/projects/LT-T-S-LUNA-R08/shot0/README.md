# PCSAFT.jl

Self-contained Julia implementation of the non-associating perturbed-chain SAFT equation of state of Gross and Sadowski.

The project uses only Julia standard functionality. External inputs use SI units:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- mass density: kg/m³
- Helmholtz energy and enthalpy: J/mol
- entropy: J/(mol K)
- segment diameter: Å
- segment energy: ε/k in K
- molar mass: g/mol

The implementation uses `R = 8.31446261815324 J/(mol K)` and
`N_A = 6.0221413e23 mol⁻¹`.

Example:

```julia
include("src/PCSAFT.jl")
using .PCSAFT

m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.030]
mass = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]
x = [0.2, 0.8]

s = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, mass, kij, "vapor")
println(s.rho_mol_m3, " ", s.Z, " ", s.phi)

b = bubble_point(110.0, [0.3, 0.7], m, sigma, epsilon, mass, kij)
println(b.P_Pa, " ", b.y_vapor)
```

`evaluate_pressure` computes a fixed-density state. `evaluate_state` solves
the pressure-density relation and returns residual thermodynamic properties and
fugacity coefficients. `bubble_point` solves isothermal binary liquid-vapor
equilibrium using `xᵢ φᵢ P = yᵢ φᵢ P`.

The implementation was checked by reasoning through the supplied Gross–Sadowski
equations, SI conversions, limiting pure-fluid behavior, composition
normalization, density-root selection, and binary fugacity equilibrium
residuals.
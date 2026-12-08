# PCSAFT

Self-contained Julia implementation of the non-associating perturbed-chain SAFT equation of state for one- and two-component fluids.

The implementation uses:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol^-1`
- segment diameters in angstrom internally converted through `1 Å = 1e-10 m`
- pressure in Pa, temperature in K, density in mol/m³, mass density in kg/m³, and energies in J/mol

Usage:

```julia
include("src/PCSAFT.jl")
using .PCSAFT

x = [0.5, 0.5]
m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.030]
M = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

s = evaluate_state(298.15, 2.0e6, x, m, sigma, epsilon, M, kij, "stable")
p = evaluate_pressure(298.15, 1000.0, x, m, sigma, epsilon, kij)
b = bubble_point(110.0, [0.5, 0.5], m, sigma, epsilon, M, kij)
```

`evaluate_state` returns molar and mass density, `Z`, residual Helmholtz energy, residual enthalpy, residual entropy, fugacity coefficients, and a `converged` flag. `evaluate_pressure` evaluates the EOS at fixed molar density. `bubble_point` solves the isothermal binary vapor-liquid equilibrium using equal component fugacities.

Only non-associating PC-SAFT is implemented. Association and polar contributions are intentionally outside the submission scope.
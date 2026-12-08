# PC-SAFT

Self-contained Julia implementation of the non-associating perturbed-chain SAFT equation of state.

The project uses only Julia standard language functionality. External inputs are SI quantities:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- mass density: kg/m³
- energy: J/mol
- entropy: J/(mol K)
- segment diameter `sigma_A`: Å
- `epsilon_K`: ε/k in K

The gas constant is `R = 8.31446261815324 J/(mol K)`. Avogadro's constant is
`6.02214076e23 mol⁻¹`.

The public entry points are:

```julia
include("src/PCSAFT.jl")
using .PCSAFT

x = [1.0]
m = [1.0]
sigma = [3.7039]
epsilon = [150.03]
M = [16.0425]
kij = zeros(1, 1)

state = evaluate_state(298.15, 1.0e6, x, m, sigma, epsilon, M, kij, "stable")
pressure = evaluate_pressure(298.15, 100.0, x, m, sigma, epsilon, kij)
```

For a binary isothermal bubble point:

```julia
x = [0.5, 0.5]
bubble = bubble_point(300.0, x, m, sigma, epsilon, M, kij)
```

`phase` may be `"stable"`, `"vapor"`, or `"liquid"`. Composition vectors are normalized internally after checking that all entries are nonnegative and that the sum is positive. `kij` must be symmetric with a zero diagonal.

The implementation includes the Gross–Sadowski hard-chain reference term, Boublik–Mansoori hard-sphere expressions, second-order perturbation dispersion terms, temperature-dependent collision diameters, pressure/density root selection, residual enthalpy and residual entropy, fugacity coefficients, and binary bubble-point iteration.

Residual entropy follows the fixed-density Helmholtz convention used by the supplied reference values:
`Sres = -R*(alpha_res + T*d(alpha_res)/dT)` at fixed density and composition.

A reasoning-based self-review checked dimensional conversions, pure-component limiting behavior, symmetric mixing rules, zero-density behavior, invalid-input handling, density-root selection, and the required manifest interfaces.
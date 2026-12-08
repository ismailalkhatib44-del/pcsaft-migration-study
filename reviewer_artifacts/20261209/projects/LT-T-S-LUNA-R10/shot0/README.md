# PC-SAFT in Julia

This project provides a self-contained Julia implementation of the non-associating perturbed-chain statistical associating fluid theory (PC-SAFT) equation of state for pure fluids and binary mixtures.

The implementation follows Gross and Sadowski (2001), including the hard-chain reference contribution, temperature-dependent segment diameter, second-order dispersion contribution, Berthelot-Lorentz combining rules, and symmetric binary interaction parameters.

External inputs use SI units:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- mass density: kg/m³
- Helmholtz energy: J/mol
- entropy: J/(mol K)
- segment diameter: Å
- segment energy: epsilon/k in K
- molar mass: g/mol

Example:

```julia
include("src/PCSAFT.jl")
using .PCSAFT

T = 298.15
P = 1.0e6
x = [1.0]
m = [1.0]
sigma = [3.7039]
epsilon = [150.03]
MW = [16.0425]
kij = zeros(1, 1)

state = evaluate_state(T, P, x, m, sigma, epsilon, MW, kij, "stable")
pressure = evaluate_pressure(T, 1.0e3, x, m, sigma, epsilon, kij)
```

`evaluate_state` returns density, compressibility factor, residual Helmholtz energy, residual enthalpy, residual entropy, fugacity coefficients, and a `converged` flag.

`evaluate_pressure` evaluates the fixed-density equation of state.

`bubble_point` solves binary isothermal vapor-liquid equilibrium from a strictly interior liquid composition and returns pressure, vapor composition, both phase densities, and convergence status.

The only additional physical constant used is Avogadro's number, `6.02214076e23 mol^-1`. Association and polar contributions are intentionally outside scope.
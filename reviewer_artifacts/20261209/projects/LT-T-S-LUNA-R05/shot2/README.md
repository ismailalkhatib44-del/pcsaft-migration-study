# PCSAFT

Self-contained Julia implementation of the non-associating perturbed-chain SAFT equation of state for one- and two-component systems.

External units are SI except for segment diameter, which is supplied in angstroms:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- mass density: kg/m³
- energy: J/mol
- heat capacity: J/(mol K)
- segment diameter: Å
- molar mass: g/mol

The implementation uses:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol^-1`
- `1 Å = 1e-10 m`

The public entry points are declared in `submission.toml`:

```julia
include("src/PCSAFT.jl")
using .PCSAFT

x = [0.5, 0.5]
m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.030]
M = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

state = evaluate_state(
    298.15, 2.0e6, x, m, sigma, epsilon, M, kij, "stable"
)

pressure = evaluate_pressure(
    298.15, 1000.0, x, m, sigma, epsilon, kij
)

bubble = bubble_point(
    110.0, [0.5, 0.5], m, sigma, epsilon, M, kij
)
```

`evaluate_state` returns canonical density fields, reference-compatible density aliases, `Z`, residual Helmholtz energy, residual enthalpy, residual entropy, fugacity coefficients, and `converged`.

Association and polar contributions are outside scope.
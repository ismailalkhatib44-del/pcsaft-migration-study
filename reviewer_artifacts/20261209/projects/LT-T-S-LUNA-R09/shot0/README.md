# PC-SAFT in Julia

This project provides a self-contained implementation of the non-associating perturbed-chain SAFT equation of state for pure fluids and binary mixtures.

All public inputs use SI units except `sigma_A`, which is the segment diameter in ångström:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- mass density: kg/m³
- segment energy: epsilon/k in K
- molar mass: g/mol

The implementation uses the Gross–Sadowski PC-SAFT universal coefficients, temperature-dependent hard-segment diameters, hard-chain and dispersive contributions, Berthelot–Lorentz combining rules, and supplied symmetric binary `kij` values. Association and polar terms are not included.

```julia
include("src/PCSAFT.jl")
using .PCSAFT

m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.030]
mw = [28.0134, 16.0425]
x = [0.2, 0.8]
kij = [0.0 0.03; 0.03 0.0]

state = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, mw, kij, "vapor")
pressure = evaluate_pressure(90.0, state.rho_mol_m3,
                             x, m, sigma, epsilon, kij)

bubble = bubble_point(110.0, [0.3, 0.7], m, sigma, epsilon, mw, kij)
```

The manifest is in `submission.toml`; the entry file is `src/PCSAFT.jl`. The gas constant is `R = 8.31446261815324 J/(mol K)` and Avogadro's constant is `6.02214076×10²³ mol⁻¹`. Valid calculations report `converged = true`; unsuccessful density or bubble-point solves return `converged = false` with `NaN` outputs.
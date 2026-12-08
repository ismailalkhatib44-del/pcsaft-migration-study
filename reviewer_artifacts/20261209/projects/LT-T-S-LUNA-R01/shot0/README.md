# PCSAFT.jl

Self-contained Julia implementation of the non-associating perturbed-chain SAFT equation of state of Gross and Sadowski.

The public API uses SI units:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- mass density: kg/m³
- energy: J/mol
- heat capacity: J/(mol K)
- segment diameter: Å
- segment energy: epsilon/k in K
- molar mass input: g/mol

The model uses `R = 8.31446261815324 J/(mol K)` and `N_A = 6.02214076e23 mol⁻¹`. Association and polar terms are intentionally excluded.

Example:

```julia
include("src/PCSAFT.jl")
using .PCSAFT

m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.030]
mw = [28.0134, 16.0425]
x = [0.5, 0.5]
kij = [0.0 0.03; 0.03 0.0]

s = evaluate_state(298.15, 2.0e6, x, m, sigma, epsilon, mw, kij, "stable")
p = evaluate_pressure(298.15, s.rho_mol_m3, x, m, sigma, epsilon, kij)
b = bubble_point(110.0, x, m, sigma, epsilon, mw, kij)
```

The submission manifest is `submission.toml`, and the entry file is `src/PCSAFT.jl`. The implementation performs density-root selection for vapor, liquid, and stable states, evaluates residual thermodynamic properties from the Helmholtz energy, and solves binary isothermal bubble points by fugacity equality.
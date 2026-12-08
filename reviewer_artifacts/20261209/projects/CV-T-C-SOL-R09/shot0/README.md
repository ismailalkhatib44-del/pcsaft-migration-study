# PCSAFTTitan

A self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation of state for pure fluids and binary mixtures. It uses only Julia Base and accepts explicit component parameters.

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). Segment diameters are supplied in ångström. The constants are `R = 8.31446261815324 J/(mol K)` and the exact SI Avogadro constant `N_A = 6.02214076e23 mol⁻¹`.

## Use

```julia
include("src/PCSAFTTitan.jl")
using .PCSAFTTitan

m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.030]
mass = [28.0134, 16.0425]
x = [0.5, 0.5]
kij = [0.0 0.03; 0.03 0.0]

s = evaluate_state(298.15, 8.0e6, x, m, sigma, epsilon,
                   mass, kij, "stable")
p = evaluate_pressure(298.15, 3500.0, x, m, sigma, epsilon, kij)
b = bubble_point(110.0, [0.2, 0.8], m, sigma, epsilon,
                 mass, kij)
```

`evaluate_state` returns molar and mass density, compressibility factor, residual Helmholtz energy, residual enthalpy, residual isochoric entropy, fugacity coefficients, and a convergence flag. Phase selection accepts `"stable"`, `"vapor"`, or `"liquid"`.

`evaluate_pressure` evaluates a homogeneous state at fixed molar density.

`bubble_point` solves binary isothermal fugacity equality and reports normalized vapor composition and both phase densities. It returns `converged=false` if no separated-phase bracket is found.

The implementation uses the Gross–Sadowski universal dispersion constants, Barker–Henderson temperature-dependent segment diameters, Lorentz–Berthelot combining rules, and the supplied symmetric `kij`. Association and polar contributions are intentionally outside scope.
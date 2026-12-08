# TitanPCSAFT

A self-contained Julia implementation of the non-associating Perturbed-Chain Statistical Associating Fluid Theory equation of state.

The implementation follows the Gross–Sadowski PC-SAFT formulation supplied with this project. Association and polar-interaction terms are intentionally outside scope.

## Units

External inputs and outputs use:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- mass density: kg/m³
- molar mass: g/mol
- residual Helmholtz energy: J/mol
- residual enthalpy: J/mol
- residual entropy: J/(mol K)
- segment diameter: Å
- segment energy parameter `epsilon/k`: K

The gas constant is `R = 8.31446261815324 J/(mol K)`.

The implementation uses the exact SI Avogadro constant `N_A = 6.02214076e23 mol⁻¹`.

## Public API

```julia
include("src/TitanPCSAFT.jl")
using .TitanPCSAFT

state = evaluate_state(
    298.15, 1.0e6, [1.0], [1.2414], [3.2992],
    [89.223], [28.0134], zeros(1, 1), "stable"
)

pressure = evaluate_pressure(
    298.15, 404.64, [1.0], [1.2414], [3.2992],
    [89.223], zeros(1, 1)
)
```

`evaluate_state` returns density, compressibility, residual Helmholtz energy, residual enthalpy, residual entropy, fugacity data, and convergence status.

`evaluate_pressure` returns pressure and thermodynamic properties at fixed molar density.

`bubble_point` calculates an isothermal binary bubble point.
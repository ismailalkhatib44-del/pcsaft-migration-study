# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation of state for one- and two-component systems.

Only Julia standard functionality is used. External inputs use SI units:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- segment diameter: Å
- segment energy parameter: K
- molar mass: g/mol

The molar mass is validated and retained as an explicit input, although it is not needed by the PC-SAFT residual equation itself.

The public entry points are:

```julia
include("src/PCSAFT.jl")
using .PCSAFT

m = [1.0]
sigma = [3.7039]
epsilon = [150.03]
mass = [16.0425]
kij = zeros(1, 1)

state = evaluate_state(298.15, 1.0e6, [1.0], m, sigma, epsilon, mass, kij, "stable")
pressure = evaluate_pressure(298.15, 400.0, [1.0], m, sigma, epsilon, kij)
```

For a binary isothermal bubble point:

```julia
bubble = bubble_point(
    298.15, [0.5, 0.5],
    [1.0, 2.0020],
    [3.7039, 3.6184],
    [150.03, 208.11],
    [16.0425, 44.0956],
    [0.0 0.0; 0.0 0.0]
)
```

`evaluate_state` returns molar density, compressibility factor, residual Helmholtz energy, residual enthalpy, residual entropy, fugacity coefficients, logarithmic fugacity coefficients, and `converged`.

The implementation follows the equations and universal coefficients in Gross and Sadowski, *Ind. Eng. Chem. Res.* 40 (2001), including temperature-dependent segment diameters, hard-chain reference terms, second-order dispersion terms, composition derivatives for fugacity, and vapor/liquid density-root selection.

The frozen submission manifest is `submission.toml`; its entry file is `src/PCSAFT.jl`.
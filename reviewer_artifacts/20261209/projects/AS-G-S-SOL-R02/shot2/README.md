# GrossPCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT equation of state for pure fluids and binary mixtures.

The submission manifest is `submission.toml`, and the entry file is
`src/GrossPCSAFT.jl`.

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K).
`sigma_A` is supplied in ångström, `epsilon_K` is epsilon/k in kelvin,
and molar masses are supplied in g/mol.

Constants:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol⁻¹`
- maximum accepted packing fraction: `0.7404`

Example:

```julia
using GrossPCSAFT

state = evaluate_state(
    298.15,
    1.0e6,
    [1.0],
    [1.0],
    [3.7039],
    [150.03],
    [16.0425],
    zeros(1, 1),
    "stable",
)

fixed = evaluate_pressure(
    298.15,
    411.0,
    [1.0],
    [1.0],
    [3.7039],
    [150.03],
    zeros(1, 1),
)
```

`evaluate_state` returns molar density, mass density, compressibility
factor, residual Helmholtz energy, residual enthalpy, residual entropy,
fugacity coefficients, and convergence status. The residual entropy is
evaluated from the residual Helmholtz energy at fixed molar density,
`Sres/R = -a_res - T(∂a_res/∂T)_rho,x`.

`evaluate_pressure` evaluates pressure and residual Helmholtz energy at
fixed molar density.

`bubble_point` calculates a binary isothermal bubble point using equality
of component fugacities between liquid and vapor roots.

Inputs are validated for dimensions, positivity, composition, and
symmetric zero-diagonal interaction matrices. Numerical failures are
reported with `converged = false`.
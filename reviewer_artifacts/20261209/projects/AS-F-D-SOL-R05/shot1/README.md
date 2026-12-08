# PCSAFT

A self-contained Julia implementation of the non-associating Gross–Sadowski perturbed-chain SAFT equation of state. It supports pure fluids and mixtures in homogeneous-state calculations and binary isothermal bubble-point calculations.

Only Julia Base is used. Association and explicit polar contributions are outside scope.

## Units and constants

External inputs and outputs use K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). Molar mass is supplied in g/mol, while `sigma_A` is supplied in Å.

The implementation uses:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol⁻¹`

`Sres_J_mol_K` follows the fixed-volume residual-entropy convention:

`Sres/R = -T(∂a_res/∂T)_rho,x - a_res`

The pressure-coordinate residual entropy of Gross and Sadowski equation A.48 is obtained by adding `R*log(Z)`.

## Loading and interfaces

```julia
using PCSAFT
```

The manifest exposes:

- `evaluate_state`
- `evaluate_pressure`
- `bubble_point`

Example:

```julia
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
```

`phase` may be `"stable"`, `"vapor"`, or `"liquid"`. The state result includes molar and mass density, `Z`, residual Helmholtz energy, residual enthalpy, residual entropy, fugacity coefficients, and a convergence flag.

Fixed-density pressure:

```julia
pstate = evaluate_pressure(
    298.15, 411.0, [1.0], [1.0], [3.7039], [150.03], zeros(1, 1)
)
```

Binary bubble point:

```julia
bubble = bubble_point(
    423.15,
    [0.5, 0.5],
    [1.0, 2.0020],
    [3.7039, 3.6184],
    [150.03, 208.11],
    [16.0425, 44.0956],
    [0.0 0.0; 0.0 0.0],
)
```

Inputs are validated for dimensions, finiteness, positivity, composition, and symmetric zero-diagonal `kij`. Unsuccessful numerical calculations return `converged=false` with NaN result values.
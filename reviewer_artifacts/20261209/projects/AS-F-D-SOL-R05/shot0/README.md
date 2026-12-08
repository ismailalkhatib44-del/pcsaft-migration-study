# PCSAFT

A self-contained Julia implementation of the non-associating
Gross–Sadowski perturbed-chain SAFT equation of state. It supports pure
fluids and mixtures in homogeneous-state calculations and binary
isothermal bubble-point calculations.

The implementation uses only Julia Base. Association and explicit polar
contributions are outside its scope.

## Units and constants

Inputs and outputs use:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- mass density: kg/m³
- energy: J/mol
- entropy: J/(mol K)
- molar mass input: g/mol
- `sigma_A`: Å

The gas constant is `8.31446261815324 J/(mol K)`. The Avogadro constant
used for conversion between molar density and Å⁻³ is
`6.02214076e23 mol⁻¹`.

## Loading

```julia
using PCSAFT
```

The submission manifest maps the required entry points to:

- `PCSAFT.evaluate_state`
- `PCSAFT.evaluate_pressure`
- `PCSAFT.bubble_point`

Inputs are explicit parameter arrays. Component names and hidden
parameter lookup tables are not used.

## Homogeneous state

```julia
state = evaluate_state(
    298.15,                 # T_K
    1.0e6,                  # P_Pa
    [1.0],                  # x
    [1.0],                  # m
    [3.7039],               # sigma_A
    [150.03],               # epsilon_K = epsilon/k
    [16.0425],              # molar_mass_g_mol
    zeros(1, 1),            # kij
    "stable",
)
```

`phase` may be `"stable"`, `"vapor"`, or `"liquid"`. Vapor and liquid
select the lowest- and highest-density roots. Stable selection compares
the residual Gibbs energy of all detected roots.

The result contains `rho_mol_m3`, `rho_mass_kg_m3`, `Z`,
`Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`, `phi`, `lnphi`, and
`converged`.

## Fixed-density pressure

```julia
pstate = evaluate_pressure(
    298.15,
    411.0,
    [1.0],
    [1.0],
    [3.7039],
    [150.03],
    zeros(1, 1),
)
```

The result contains `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

## Binary bubble point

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

The result contains `P_Pa`, normalized `y_vapor`,
`rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`.

## Numerical behavior

Compositions are normalized after validation. Temperatures, pressures,
densities, molecular parameters, and molar masses must be finite and
positive. `kij` must be finite, symmetric, dimensionally consistent,
and have a zero diagonal.

Density roots are bracketed within the PC-SAFT physical packing range.
Residual enthalpy and entropy use a fourth-order centered temperature
derivative of the residual Helmholtz energy. Fugacity coefficients use
a fourth-order fixed-volume mole-number derivative, which preserves the
thermodynamic definition for mixtures and supports zero mole fractions
with a forward stencil.

Bubble points use liquid/vapor fugacity equality, damped vapor
composition iteration, logarithmic pressure bracketing, and safeguarded
refinement. Failed root or equilibrium calculations return
`converged=false` and NaN values rather than reporting an invalid state.

The implementation was consistency-reviewed against equations
A.3–A.31 and Table 1 of Gross and Sadowski (2001), including ideal-gas
limits, pure-component reduction, pressure reconstruction, residual
property identities, binary permutation invariance, and the supplied
20-state reference matrix.
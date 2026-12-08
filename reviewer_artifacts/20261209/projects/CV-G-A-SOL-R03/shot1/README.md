# PCSAFT.jl

A self-contained Julia implementation of the non-associating Gross–Sadowski (2001) perturbed-chain SAFT equation of state.

It supports pure fluids and mixtures using explicit parameters, including:

- fixed-density pressure calculations;
- homogeneous density-root selection;
- residual Helmholtz energy, enthalpy, and entropy;
- component fugacity coefficients;
- binary isothermal bubble points.

Only Julia standard-library modules are used.

## Units and constants

External quantities use:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- molar energy: J/mol
- molar entropy: J/(mol K)
- molar mass: g/mol
- `sigma_A`: angstrom
- `epsilon_K`: epsilon divided by Boltzmann's constant, in K

The gas constant is `8.31446261815324 J/(mol K)`. Number-density conversion uses the exact SI Avogadro constant `6.02214076e23 mol⁻¹`.

`Sres_J_mol_K` follows the supplied reference convention for residual entropy at the state's temperature and molar volume. The corresponding pressure-reference residual entropy is obtained by adding `R*log(Z)`.

Association and explicit polar contributions are outside scope.

## Loading

```julia
include("src/PCSAFT.jl")
using .PCSAFT
```

## Fixed-density pressure

```julia
result = evaluate_pressure(
    298.15,
    411.0,
    [1.0],
    [1.0],
    [3.7039],
    [150.03],
    zeros(1, 1)
)

result.P_Pa
result.Z
result.Ares_J_mol
result.converged
```

## Homogeneous state

```julia
result = evaluate_state(
    298.15,
    1.0e6,
    [1.0],
    [1.0],
    [3.7039],
    [150.03],
    [16.0425],
    zeros(1, 1),
    "stable"
)

result.rho_mol_m3
result.Z
result.phi
result.Ares_J_mol
result.Hres_J_mol
result.Sres_J_mol_K
result.converged
```

The phase selector may be `"vapor"`, `"liquid"`, or `"stable"`. Stable selection compares residual Gibbs energies of mechanically stable density roots.

## Binary bubble point

```julia
bubble = bubble_point(
    230.0,
    [0.5, 0.5],
    [1.0, 2.002],
    [3.7039, 3.6184],
    [150.03, 208.11],
    [16.0425, 44.0956],
    [0.0 0.0; 0.0 0.0]
)

bubble.P_Pa
bubble.y_vapor
bubble.rho_liquid_mol_m3
bubble.rho_vapor_mol_m3
bubble.converged
```

The bubble solver enforces pressure and component-fugacity equality. It uses multiple physical initializations and composition continuation when a direct solve does not reach the two-phase branch.

Inputs are dimension-checked, compositions are normalized, and nonpositive thermodynamic inputs are rejected. Failed nonlinear calculations return `converged = false`.

The implementation follows equations A.3–A.31 and A.46–A.50 of Gross and Sadowski, including the corrected inverse in equation A.11.
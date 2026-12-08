# PCSAFT.jl

A self-contained implementation of the non-associating Gross–Sadowski
PC-SAFT equation of state for pure fluids and mixtures. It uses only Julia
Base and accepts explicit component parameters.

## Units and conventions

Inputs and outputs use SI units except `sigma_A`, which is in angstrom.

- Temperature: K
- Pressure: Pa
- Molar density: mol/m3
- Energies: J/mol
- Entropy: J/(mol K)
- Molar mass input: g/mol
- `epsilon_K`: epsilon divided by Boltzmann's constant, in K
- `kij`: symmetric matrix with zero diagonal
- Gas constant: `8.31446261815324 J/(mol K)`
- Avogadro constant: `6.02214076e23 mol^-1`

`Ares_J_mol`, `Hres_J_mol`, and `Sres_J_mol_K` are residual properties.
Residual entropy uses the same-density ideal-gas reference, consistent with
the supplied reference states.

## Loading

```julia
include("src/PCSAFT.jl")
using .PCSAFT
```

## Homogeneous state

```julia
result = evaluate_state(
    298.15, 1.0e6,
    [1.0],
    [1.0],
    [3.7039],
    [150.03],
    [16.0425],
    zeros(1, 1),
    "stable"
)
```

The final argument may be `"stable"`, `"vapor"`, or `"liquid"`. The result
contains molar density, compressibility factor, residual Helmholtz energy,
residual enthalpy, residual entropy, fugacity coefficients, and a convergence
flag.

## Fixed-density pressure

```julia
p = evaluate_pressure(
    298.15, 400.0,
    [1.0], [1.0], [3.7039], [150.03], zeros(1, 1)
)
```

## Binary bubble point

```julia
b = bubble_point(
    250.0,
    [0.5, 0.5],
    [1.0, 2.0020],
    [3.7039, 3.6184],
    [150.03, 208.11],
    [16.0425, 44.0956],
    [0.0 0.0; 0.0 0.0]
)
```

Bubble-point calculations use equality of component fugacities, damped
successive substitution, and a safeguarded Newton refinement.

Run `selfcheck()` for a round-trip density/pressure consistency check.
Association and polar contributions are intentionally outside the project
scope.
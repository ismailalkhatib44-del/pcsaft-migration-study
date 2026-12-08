# PCSAFT.jl

A self-contained Julia implementation of the original non-associating
Gross–Sadowski PC-SAFT equation of state for pure fluids and binary mixtures.

## Interfaces

The submission manifest exposes:

- `evaluate_state`
- `evaluate_pressure`
- `bubble_point`

Load the module with:

```julia
include("src/PCSAFT.jl")
using .PCSAFT
```

## Units and conventions

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K).
` sigma_A ` is supplied in angstrom and ` epsilon_K ` in kelvin.
The implementation uses
`R = 8.31446261815324 J/(mol K)` and
`N_A = 6.02214076e23 mol⁻¹`.

The returned `Sres_J_mol_K` follows the supplied legacy implementation:
the residual entropy at specified molar volume and temperature,
`Sres/R = -T(∂a_res/∂T)_rho,x - a_res`.
The residual enthalpy follows
`Hres/(RT) = -T(∂a_res/∂T)_rho,x + Z - 1`.

Association and polar contributions are outside scope. Inputs are explicit
component parameters; the implementation contains no compound-name lookup.

## Example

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

For phase selection, `"vapor"` chooses the lowest-density root, `"liquid"`
the highest-density root, and `"stable"` the root with the lowest residual
molar Gibbs energy.

Invalid dimensions, nonpositive state variables, invalid compositions, and
invalid `kij` matrices raise clear errors. Numerical failures are returned
with `converged=false`.
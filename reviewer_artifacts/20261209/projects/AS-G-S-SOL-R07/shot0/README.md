# PCSAFT.jl

A self-contained Julia implementation of the non-associating Gross–Sadowski
(2001) PC-SAFT equation of state. It supports pure fluids and binary mixtures
using explicit component parameters and symmetric binary interaction
parameters. Only Julia standard functionality is used.

## Conventions

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K).
`sigma_A` is supplied in angstrom, `epsilon_K` is epsilon/k in kelvin, and
molar masses are in g/mol. The implementation uses:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol^-1`
- `1 Å³ = 1e-30 m³`

`Ares_J_mol` is the residual Helmholtz energy. `Hres_J_mol` follows
`Hres/(RT) = -T(∂a_res/∂T)_rho + Z - 1`. `Sres_J_mol_K` uses the ideal gas at
the same temperature and molar density as reference:
`Sres/R = -(a_res + T(∂a_res/∂T)_rho)`.

## Loading

```julia
include("src/PCSAFT.jl")
using .PCSAFT
```

## Example

```julia
T = 298.15
P = 1.0e6
x = [1.0]
m = [1.0]
sigma = [3.7039]
epsilon = [150.03]
molar_mass = [16.0425]
kij = zeros(1, 1)

state = evaluate_state(
    T, P, x, m, sigma, epsilon, molar_mass, kij, "stable"
)

fixed_density = evaluate_pressure(
    T, state.rho_mol_m3, x, m, sigma, epsilon, kij
)
```

For a binary bubble point:

```julia
result = bubble_point(
    423.15,
    [0.5, 0.5],
    [1.0, 2.0020],
    [3.7039, 3.6184],
    [150.03, 208.11],
    [16.0425, 44.0956],
    zeros(2, 2)
)
```

State phases are `"stable"`, `"vapor"`, or `"liquid"`. Density roots are
located over the physical packing-fraction interval and mechanically unstable
roots are discarded. `"stable"` chooses the root with the lowest residual
Gibbs energy. Failed numerical phase or bubble calculations return
`converged = false`; malformed dimensions, units, compositions, and parameter
matrices raise `ArgumentError`.

The implementation was self-reviewed against the supplied equations,
universal coefficient table, SI conversion rules, pure/mixture limiting
behavior, pressure identity `P = Z rho R T`, and the supplied public-state
conventions.
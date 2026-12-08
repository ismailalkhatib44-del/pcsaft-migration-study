# PCSAFT.jl

A self-contained Julia implementation of the Gross–Sadowski (2001)
non-associating PC-SAFT equation of state. It supports explicit parameters for
pure fluids and mixtures, homogeneous density calculations, residual
properties, fugacity coefficients, and isothermal binary bubble points.

Only Julia standard-library functionality is used.

## Units and conventions

Inputs and outputs use SI units except for `sigma_A`, which is in angstrom:

- temperature: K
- pressure: Pa
- molar density: mol/m3
- mass density: kg/m3
- energy: J/mol
- entropy: J/(mol K)
- molar mass input: g/mol
- `epsilon_K`: epsilon divided by Boltzmann's constant, in K

The implementation uses `R = 8.31446261815324 J/(mol K)` and the exact SI
Avogadro constant `N_A = 6.02214076e23 mol^-1`.

`Ares_J_mol` is the residual Helmholtz energy. `Hres_J_mol` follows the
standard PC-SAFT pressure correction. `Sres_J_mol_K` is the Helmholtz residual
entropy at fixed volume and composition, `-dAres/dT`. Temperature derivatives
are evaluated with a centered five-point stencil.

Association and polar contributions are intentionally outside scope.

## Loading

```julia
include("src/PCSAFT.jl")
using .PCSAFT
```

## Fixed-density pressure

```julia
x = [1.0]
m = [1.0]
sigma = [3.7039]
epsilon = [150.03]
kij = zeros(1, 1)

p = evaluate_pressure(298.15, 411.0, x, m, sigma, epsilon, kij)
```

The result contains `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

## Homogeneous state

```julia
state = evaluate_state(
    298.15, 1.0e6,
    [1.0],
    [1.0],
    [3.7039],
    [150.03],
    [16.0425],
    zeros(1, 1),
    "stable",
)
```

Use `"vapor"` for the lowest-density root, `"liquid"` for the highest-density
root, or `"stable"` for the root having the lowest residual Gibbs energy.
The result also contains `lnphi`, `phi`, and mass density.

## Binary bubble point

```julia
kij = [0.0 0.0; 0.0 0.0]
bubble = bubble_point(
    423.15,
    [0.5, 0.5],
    [1.0, 2.0020],
    [3.7039, 3.6184],
    [150.03, 208.11],
    [16.0425, 44.0956],
    kij,
)
```

The result contains bubble pressure, normalized vapor composition, liquid and
vapor molar densities, and a convergence flag.

Compositions are checked for nonnegative entries and normalized internally.
`kij` must be symmetric with a zero diagonal. Invalid dimensions and
nonphysical primary inputs raise `ArgumentError` or `DimensionMismatch`.
Numerical failures return `converged=false` rather than reporting a state as
valid.

## Self-checks

Run:

```julia
include("test/runtests.jl")
```

The checks exercise methane fixed-pressure and fixed-density calculations,
the dilute limit, mixture symmetry, validation, and required result fields.
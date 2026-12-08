# PCSAFT.jl

A self-contained Julia implementation of the non-associating
Gross–Sadowski PC-SAFT equation of state for one- and two-component
systems. It uses only Julia Base and accepts explicit component
parameters.

Association and polar contributions are intentionally outside scope.

## Interfaces

The names used by the evaluator are declared in `submission.toml`.

```julia
include("src/PCSAFT.jl")
using .PCSAFT

state = evaluate_state(
    298.15,                 # T, K
    1.0e6,                  # P, Pa
    [1.0],                  # mole fractions
    [1.0],                  # segment numbers
    [3.7039],               # sigma, angstrom
    [150.03],               # epsilon/k, K
    [16.0425],              # molar mass, g/mol
    zeros(1, 1),            # kij
    "stable",
)

fixed_density = evaluate_pressure(
    298.15,
    411.0,                  # mol/m^3
    [1.0],
    [1.0],
    [3.7039],
    [150.03],
    zeros(1, 1),
)
```

A binary bubble point uses the same component ordering:

```julia
bubble = bubble_point(
    300.0,
    [0.5, 0.5],
    [2.0020, 3.0576],
    [3.6184, 3.7983],
    [208.11, 236.77],
    [44.0956, 86.1754],
    [0.0 0.0; 0.0 0.0],
)
```

## Units and conventions

External units are:

- temperature: K
- pressure: Pa
- molar density: mol/m^3
- residual Helmholtz and enthalpy: J/mol
- residual entropy: J/(mol K)
- molar mass input: g/mol
- `sigma_A`: angstrom
- `epsilon_K`: epsilon/k in K

The returned `Z` is the compressibility factor itself. Some public
reference displays label `Z - 1` as the compressibility field; this
implementation does not use that display convention.

Constants are `R = 8.31446261815324 J/(mol K)` and the exact SI
Avogadro constant `N_A = 6.02214076e23 mol^-1`.

## Numerical behavior

Density roots are bracketed in packing-fraction space below
`eta = 0.74045`. `"vapor"` selects the lowest-density root,
`"liquid"` selects the highest-density root, and `"stable"` selects
the root with the lowest Gibbs-energy departure.

Pressure and residual-property derivatives are taken from the same
residual Helmholtz kernel using complex-step differentiation.
Fugacity coefficients are obtained from mole-number derivatives at
fixed temperature and volume.

Invalid dimensions, parameters, compositions, or phase names raise a
clear exception. A valid calculation for which no physical root or
bubble-point bracket is found returns `converged = false` and `NaN`
for unavailable scalar results.
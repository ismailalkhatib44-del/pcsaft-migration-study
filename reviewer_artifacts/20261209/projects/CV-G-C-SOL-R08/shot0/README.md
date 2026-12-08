# PCSAFT.jl

A self-contained implementation of the original Gross–Sadowski (2001)
non-associating PC-SAFT equation of state. It supports pure fluids and binary
mixtures using explicit component parameters; no compound database or
third-party package is used.

## Units and conventions

- Temperature: K
- Pressure: Pa
- Molar density: mol/m³
- Segment diameter `sigma_A`: Å
- `epsilon_K`: ε/k in K
- Molar mass: g/mol
- Residual energies and enthalpies: J/mol
- Residual entropy: J/(mol K)

The constants are `R = 8.31446261815324 J/(mol K)` and the exact SI Avogadro
constant `N_A = 6.02214076e23 mol⁻¹`. `Sres_J_mol_K` uses the legacy
constant-density ideal-gas reference represented by the supplied public
reference results. Fugacity coefficients use the standard constant-pressure
departure convention.

## Loading and use

```julia
include("src/PCSAFT.jl")
using .PCSAFT

m = [1.0]
sigma = [3.7039]
epsilon = [150.03]
mass = [16.0425]
kij = zeros(1, 1)

state = evaluate_state(
    298.15, 1.0e6, [1.0], m, sigma, epsilon, mass, kij, "stable"
)

fixed_density = evaluate_pressure(
    298.15, 411.0, [1.0], m, sigma, epsilon, kij
)
```

A binary bubble point uses the same explicit parameter vectors:

```julia
bubble = bubble_point(
    T, x_liquid, m, sigma, epsilon, molar_mass, kij
)
```

`evaluate_state` accepts `"stable"`, `"vapor"`, or `"liquid"`. Density roots
are bracketed over the physically meaningful packing-fraction interval and
mechanically unstable roots are rejected. Bubble calculations enforce
liquid/vapor density separation. Every result includes `converged`; numerical
failures return `converged=false` and non-finite property fields rather than
silently reporting a valid state.

The implementation follows equations A.3–A.45 of Gross and Sadowski. Pressure,
temperature, and composition derivatives are obtained directly from the
residual Helmholtz energy using complex-step differentiation. Input dimensions,
composition, positivity, and interaction-matrix symmetry are checked before
calculation.
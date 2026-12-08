# PCSAFT.jl

A self-contained Julia implementation of the original Gross–Sadowski
non-associating PC-SAFT equation of state for pure fluids and binary
mixtures.

Only Julia standard libraries are used. Association, dipolar, and
quadrupolar contributions are outside the model scope.

## Conventions

Public inputs and outputs use:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- mass density: kg/m³
- energy: J/mol
- entropy: J/(mol K)
- `sigma_A`: Å
- `epsilon_K`: ε/k in K
- molar mass input: g/mol

The implementation uses
`R = 8.31446261815324 J/(mol K)` and the exact SI Avogadro constant
`N_A = 6.02214076e23 mol⁻¹`. Internally, molar density is converted to
molecular number density in Å⁻³.

Vectors always use the same component order. Mole fractions must be
nonnegative and sum to one. `kij` must be a symmetric matrix with a
zero diagonal.

## Loading

```julia
include("src/PCSAFT.jl")
using .PCSAFT
```

The callable names are also declared in `submission.toml`.

## Homogeneous state

```julia
result = evaluate_state(
    298.15,                    # T, K
    1.0e6,                    # P, Pa
    [1.0],                    # composition
    [1.0],                    # segment number m
    [3.7039],                 # sigma, Å
    [150.03],                 # epsilon/k, K
    [16.0425],                # molar mass, g/mol
    zeros(1, 1),              # kij
    "stable",                 # stable, vapor, or liquid
)
```

The result contains `rho_mol_m3`, `rho_mass_kg_m3`, `Z`,
`Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`, `lnphi`, `phi`, and
`converged`.

`"vapor"` selects the lowest-density pressure root, `"liquid"` selects
the highest-density root, and `"stable"` selects the root with the
lowest molar Gibbs energy among the available roots.

## Fixed-density pressure

```julia
result = evaluate_pressure(
    298.15,
    411.0,
    [1.0],
    [1.0],
    [3.7039],
    [150.03],
    zeros(1, 1),
)
```

This returns `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

## Binary bubble point

```julia
result = bubble_point(
    423.15,
    [0.5, 0.5],
    [1.0, 2.0020],
    [3.7039, 3.6184],
    [150.03, 208.11],
    [16.0425, 44.0956],
    zeros(2, 2),
)
```

The result contains `P_Pa`, normalized `y_vapor`,
`rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`. A
supercritical system or a failed phase-equilibrium iteration is
reported with `converged = false`.

The density solver brackets all detected physical roots below the
hard-sphere closest-packing limit. It does not silently present failed
iterations as valid states.
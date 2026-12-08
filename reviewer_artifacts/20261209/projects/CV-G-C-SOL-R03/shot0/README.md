# PCSAFT.jl

A self-contained Julia implementation of the non-associating perturbed-chain
SAFT equation of state described by Gross and Sadowski, *Ind. Eng. Chem. Res.*
**40** (2001), 1244–1260.

The implementation supports pure fluids and binary mixtures with explicit
component parameters. It includes hard-sphere, hard-chain, and dispersion
contributions; association and polar contributions are outside its scope.

## Units and conventions

Inputs and outputs use SI units except for `sigma_A`, which is in angstrom:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- mass density: kg/m³
- energy: J/mol
- entropy: J/(mol K)
- `epsilon_K`: epsilon divided by Boltzmann's constant, in K
- molar mass input: g/mol

The implementation uses:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol^-1`

Compositions are normalized after validation. `kij` must be symmetric with a
zero diagonal. Residual entropy is reported on the `(T,P)` convention of
Gross and Sadowski Appendix A.

## Loading

```julia
include("src/PCSAFT.jl")
using .PCSAFT
```

The callable entry points are also listed in `submission.toml`.

## Fixed-density pressure

```julia
result = evaluate_pressure(
    298.15,                 # T, K
    400.0,                  # molar density, mol/m^3
    [1.0],                  # composition
    [1.0],                  # segment number
    [3.7039],               # sigma, angstrom
    [150.03],               # epsilon/k, K
    zeros(1, 1),            # kij
)
```

The result contains `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

## Homogeneous state

```julia
state = evaluate_state(
    298.15,
    1.0e6,
    [0.5, 0.5],
    [1.2414, 1.0],
    [3.2992, 3.7039],
    [89.223, 150.03],
    [28.0134, 16.0425],
    [0.0 0.03; 0.03 0.0],
    "stable",
)
```

The phase selector may be `"stable"`, `"vapor"`, or `"liquid"`. Results
include molar and mass density, `Z`, residual Helmholtz energy, residual
enthalpy, residual entropy, fugacity coefficients, their logarithms, and a
convergence flag.

## Binary bubble point

```julia
bubble = bubble_point(
    300.0,
    [0.4, 0.6],
    [1.0, 2.0020],
    [3.7039, 3.6184],
    [150.03, 208.11],
    [16.0425, 44.0956],
    zeros(2, 2),
)
```

The result contains `P_Pa`, normalized `y_vapor`, liquid and vapor molar
densities, and `converged`.

## Numerical behavior

Density roots are bracketed over the physically relevant packing-fraction
range. Vapor and liquid selectors choose the lowest and highest roots,
respectively; the stable selector compares homogeneous Gibbs-energy
criteria. Fugacity and caloric derivatives are evaluated with centered
high-order finite differences of the residual Helmholtz energy.

Invalid dimensions, compositions, temperatures, pressures, parameters, and
interaction matrices raise clear exceptions. A failed density or phase
equilibrium calculation returns `converged=false` and does not present
partial values as a valid result.

The included smoke tests check module loading, the dilute limit,
fixed-density pressure consistency, finite residual properties, and
composition normalization.
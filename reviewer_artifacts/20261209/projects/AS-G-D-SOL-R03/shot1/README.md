# PCSAFT

A self-contained Julia implementation of the non-associating
Gross-Sadowski perturbed-chain SAFT equation of state for pure fluids and
binary mixtures.

The implementation includes hard-sphere, hard-chain, and dispersion
contributions. Association and polar terms are outside its scope.

## Conventions

Inputs use:

- temperature in K
- pressure in Pa
- molar density in mol/m3
- segment diameter `sigma_A` in angstrom
- energy parameter `epsilon_K = epsilon/k` in K
- molar mass in g/mol
- mole-fraction compositions
- a symmetric `kij` matrix with a zero diagonal

Outputs use Pa, mol/m3, kg/m3, J/mol, and J/(mol K), as indicated by
their field names. `Sres_J_mol_K` is the residual entropy evaluated from
the Helmholtz-energy temperature derivative at fixed density.

The implementation uses
`R = 8.31446261815324 J/(mol K)` and the exact SI Avogadro constant
`N_A = 6.02214076e23 mol^-1`. One angstrom cubed is `1e-30 m3`.

## Loading

```julia
include("src/PCSAFT.jl")
using .PCSAFT
```

## Fixed-density pressure

```julia
result = evaluate_pressure(
    298.15,
    400.0,
    [1.0],
    [1.0],
    [3.7039],
    [150.03],
    zeros(1, 1),
)
```

The result contains `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

## Homogeneous state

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

The phase selector may be `"stable"`, `"vapor"`, or `"liquid"`.
The result includes molar and mass densities, `Z`, residual Helmholtz
energy, residual enthalpy, residual entropy, fugacity coefficients, their
logarithms, and `converged`.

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

The result contains bubble pressure, normalized vapor composition, both
phase densities, and `converged`.

Invalid inputs raise `ArgumentError` or `DimensionMismatch`. Numerical
failure is reported with `converged = false` and non-finite property
fields rather than being presented as a valid state.
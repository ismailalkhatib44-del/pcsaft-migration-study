# PCSAFT.jl

A self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT equation of state for pure fluids and binary mixtures. It uses only
Julia standard functionality.

## Conventions

Inputs and outputs use K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K).
`epsilon_K` means epsilon divided by Boltzmann's constant, in kelvin.
`sigma_A` is in angstrom. Molar masses are in g/mol.

The implementation uses:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol^-1`
- Lorentz–Berthelot combining rules with
  `epsilon_ij = sqrt(epsilon_i*epsilon_j)*(1-kij)`
- the universal dispersion coefficients in Gross and Sadowski (2001)
- the residual entropy convention `Sres = -(∂Ares/∂T)_(V,n)`

Association and polar contributions are not included.

## Loading

```julia
include("src/PCSAFT.jl")
using .PCSAFT
```

## Fixed-density pressure

```julia
r = evaluate_pressure(
    298.15, 411.0,
    [1.0], [1.0], [3.7039], [150.03],
    zeros(1, 1)
)
```

The result contains `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

## Homogeneous state

```julia
s = evaluate_state(
    298.15, 1.0e6,
    [1.0], [1.0], [3.7039], [150.03], [16.0425],
    zeros(1, 1), "stable"
)
```

The phase selector may be `"stable"`, `"vapor"`, or `"liquid"`. The result
contains molar and mass density, compressibility, residual Helmholtz energy,
residual enthalpy, residual entropy, fugacity coefficients, and a convergence
flag.

For a binary mixture, provide two entries and a symmetric 2-by-2 `kij`
matrix with zero diagonal.

## Binary bubble point

```julia
kij = [0.0 0.03; 0.03 0.0]
b = bubble_point(
    298.15, [0.5, 0.5],
    [1.2414, 1.0],
    [3.2992, 3.7039],
    [89.223, 150.03],
    [28.0134, 16.0425],
    kij
)
```

The result contains bubble pressure, normalized vapor composition, liquid
and vapor molar densities, and `converged`.

Invalid dimensions, compositions, temperatures, pressures, parameter values,
or `kij` matrices raise a clear error. Numerically unsuccessful state and
phase-equilibrium calculations return `converged=false` with `NaN` fields.

The repaired implementation performs diagonal `kij` validation directly and
therefore requires no unimported `LinearAlgebra.diag` function.
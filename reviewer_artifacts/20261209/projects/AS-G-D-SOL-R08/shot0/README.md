# PCSAFT

A self-contained Julia implementation of the original Gross–Sadowski
non-associating PC-SAFT equation of state for pure fluids and binary
mixtures.

The implementation uses only Julia Base. Association, dipolar, and
quadrupolar contributions are outside its scope.

## Units and conventions

Inputs and outputs use SI units except for `sigma_A`, which is supplied in
angstrom:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- mass density: kg/m³
- residual energies: J/mol
- residual entropy: J/(mol K)
- segment energy parameter `epsilon_K`: K
- molar mass input: g/mol

Constants are `R = 8.31446261815324 J/(mol K)` and
`N_A = 6.02214076e23 mol^-1`.

`Sres_J_mol_K` is the fixed-density residual entropy associated with the
residual Helmholtz energy:

`Sres/R = -a_res - T*(da_res/dT)_rho,x`

This is the convention exhibited by the supplied public reference values.

## Loading

```julia
include("src/PCSAFT.jl")
using .PCSAFT
```

## Fixed-density pressure

```julia
T = 298.15
rho = 400.0
x = [1.0]
m = [1.0]
sigma = [3.7039]
epsilon = [150.03]
kij = reshape([0.0], 1, 1)

p = evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)
```

The result contains `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

## Homogeneous state

```julia
state = evaluate_state(
    298.15,                 # K
    1.0e6,                  # Pa
    [1.0],                  # mole fractions
    [1.0],                  # segment numbers
    [3.7039],               # angstrom
    [150.03],               # K
    [16.0425],              # g/mol
    reshape([0.0], 1, 1),
    "stable"
)
```

The phase selector is `"stable"`, `"vapor"`, or `"liquid"`. The result
contains `rho_mol_m3`, `rho_mass_kg_m3`, `Z`, `Ares_J_mol`,
`Hres_J_mol`, `Sres_J_mol_K`, `phi`, `lnphi`, and `converged`.

For a binary mixture:

```julia
state = evaluate_state(
    298.15,
    8.0e6,
    [0.5, 0.5],
    [1.2414, 1.0],
    [3.2992, 3.7039],
    [89.223, 150.03],
    [28.0134, 16.0425],
    [0.0 0.030; 0.030 0.0],
    "stable"
)
```

## Binary bubble point

```julia
bubble = bubble_point(
    300.0,
    [0.4, 0.6],
    [2.0020, 3.0576],
    [3.6184, 3.7983],
    [208.110, 236.770],
    [44.0956, 86.1754],
    [0.0 0.0; 0.0 0.0]
)
```

The result contains `P_Pa`, normalized `y_vapor`,
`rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`. A false
convergence flag indicates that no distinct phase roots or fugacity-equality
solution could be established.

All composition vectors are sum-normalized internally. Invalid dimensions,
nonpositive thermodynamic inputs, invalid component parameters, and
nonsymmetric interaction matrices raise clear argument errors.
# PCSAFT

This project is a self-contained Julia implementation of the original
Gross–Sadowski non-associating PC-SAFT equation of state for pure fluids and
binary mixtures. It uses only Julia Base and standard-library test support.

Inputs are explicit component parameters; there is no compound database or
case-specific lookup. External units are K, Pa, mol/m3, J/mol, J/(mol K), and
g/mol for the requested molar-mass input. `sigma_A` is supplied in angstrom.

Constants used by the implementation are:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol^-1`
- `1 m3 = 1e30 angstrom3`

## Loading

```julia
include("src/PCSAFT.jl")
using .PCSAFT
```

## Fixed-density pressure

```julia
result = evaluate_pressure(
    298.15,                 # T, K
    411.07,                 # molar density, mol/m3
    [1.0],                  # composition
    [1.0],                  # segment number
    [3.7039],               # sigma, angstrom
    [150.03],               # epsilon/k, K
    zeros(1, 1),            # kij
)

result.P_Pa
result.Z
result.Ares_J_mol
result.converged
```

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

The phase selector is `"stable"`, `"vapor"`, or `"liquid"`. The result contains
`rho_mol_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`, `lnphi`,
`phi`, and `converged`.

`Sres_J_mol_K` is the residual entropy at the reported temperature and molar
volume,

`Sres/R = -a_res - T*(partial a_res/partial T)_rho,x`.

This is the convention represented by the supplied reference results. The
pressure-transformed residual entropy would additionally contain `R*log(Z)`.

## Binary bubble point

```julia
kij = [0.0 0.0; 0.0 0.0]
bubble = bubble_point(
    300.0,
    [0.4, 0.6],
    [2.0020, 3.0576],
    [3.6184, 3.7983],
    [208.11, 236.77],
    [44.0956, 86.1754],
    kij,
)
```

The result contains `P_Pa`, normalized `y_vapor`,
`rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`. A state for which no
distinct, fugacity-matched liquid and vapor solution is found is reported with
`converged=false`.

Compositions are sum-normalized. Temperatures, pressures, densities, component
parameters, and molar masses must be finite and positive. Interaction matrices
must be finite, symmetric, dimensionally consistent, and have a zero diagonal.

Run the included checks with:

```julia
using Pkg
Pkg.test()
```
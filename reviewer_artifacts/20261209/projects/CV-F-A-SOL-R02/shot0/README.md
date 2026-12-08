# PCSAFT.jl

A self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT equation of state for pure fluids and binary mixtures. It uses only
Julia Base and accepts explicit component parameters.

## Conventions

External units are K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K).
`sigma_A` is in angstrom, `epsilon_K` is epsilon/k in kelvin, and molar masses
are in g/mol. The constants are
`R = 8.31446261815324 J/(mol K)` and the exact SI Avogadro constant
`N_A = 6.02214076e23 mol^-1`.

`Ares_J_mol` and `Hres_J_mol` are residual molar properties. The reported
`Sres_J_mol_K` is the residual entropy at the specified temperature and
density, `-R(ares + T*(d ares/dT)_rho,x)`, matching the supplied reference
results. Fugacity coefficients use the residual chemical potential and
include the `-log(Z)` pressure conversion.

## Loading

```julia
include("src/PCSAFT.jl")
using .PCSAFT
```

## Fixed-density pressure

```julia
T = 298.15
x = [0.5, 0.5]
m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.03]
kij = [0.0 0.03; 0.03 0.0]

p = evaluate_pressure(T, 822.0, x, m, sigma, epsilon, kij)
```

## Homogeneous state

```julia
mw = [28.0134, 16.0425]
s = evaluate_state(T, 2.0e6, x, m, sigma, epsilon, mw, kij, "stable")
```

The phase selector is `"stable"`, `"vapor"`, or `"liquid"`. The result includes
molar and mass density, `Z`, residual properties, `phi`, `lnphi`, and a
`converged` flag.

## Binary bubble point

```julia
b = bubble_point(
    110.0, [0.5, 0.5], m, sigma, epsilon, mw, kij
)
```

The bubble result contains pressure, normalized vapor composition, both phase
densities, and a convergence flag.

Inputs are checked for dimensions, positivity, normalized composition, and a
symmetric zero-diagonal interaction matrix. Density roots are bracketed over
the physical packing-fraction interval. Bubble calculations use fugacity
equality with a bracketed fallback and reject non-distinct phase solutions.
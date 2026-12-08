# PCSAFT.jl

A self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT equation of state. It supports pure fluids and binary mixtures using
explicit component parameters. Association and polar contributions are not
included.

The implementation uses only Julia Base. External units are K, Pa, mol/m³,
kg/m³, J/mol, and J/(mol K). `sigma_A` is supplied in angstrom,
`epsilon_K` is epsilon/kB in kelvin, and molar masses are supplied in g/mol.
The gas constant is `8.31446261815324 J/(mol K)` and the exact SI Avogadro
constant is `6.02214076e23 mol^-1`.

## Load

```julia
include("src/PCSAFT.jl")
using .PCSAFT
```

## Homogeneous state

```julia
T = 298.15
P = 8.0e6
x = [0.5, 0.5]
m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.030]
molar_mass = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

state = evaluate_state(
    T, P, x, m, sigma, epsilon, molar_mass, kij, "stable"
)
```

`phase` may be `"stable"`, `"vapor"`, or `"liquid"`. Results include molar
and mass density, `Z`, residual Helmholtz energy, residual enthalpy, residual
constant-volume entropy, fugacity coefficients, and `converged`.

## Fixed-density pressure

```julia
pstate = evaluate_pressure(
    T, 3400.0, x, m, sigma, epsilon, kij
)
```

## Binary bubble point

```julia
bubble = bubble_point(
    110.0, [0.2, 0.8], m, sigma, epsilon, molar_mass, kij
)
```

The bubble result contains pressure, normalized vapor composition, liquid and
vapor molar densities, and a convergence flag. Calculations that cannot locate
a distinct physical phase root return `converged=false`; malformed dimensions,
nonpositive thermodynamic inputs, nonsymmetric `kij`, and invalid compositions
raise `ArgumentError` or `DimensionMismatch`.

The equations follow Gross and Sadowski, *Ind. Eng. Chem. Res.* **40**
(2001), 1244–1260. Density roots are bracketed in packing fraction, caloric
temperature derivatives are centered finite differences, and fugacity
coefficients are obtained from derivatives of the extensive residual
Helmholtz energy at fixed temperature and volume.
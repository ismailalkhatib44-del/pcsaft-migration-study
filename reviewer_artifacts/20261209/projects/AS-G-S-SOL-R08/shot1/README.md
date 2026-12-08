# GrossPCSAFT

A self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT equation of state. It supports pure fluids and binary mixtures with
explicit component parameters. Only the Julia standard library is required.

The implementation follows Gross and Sadowski, *Ind. Eng. Chem. Res.* **40**
(2001), 1244–1260. It includes the hard-chain and dispersion contributions,
Lorentz–Berthelot combining rules, symmetric binary interaction parameters,
density root selection, fugacity coefficients, residual caloric properties,
and binary isothermal bubble points.

## Units and conventions

External units are:

- temperature: K
- pressure: Pa
- molar density: mol/m3
- segment diameter `sigma_A`: angstrom
- `epsilon_K`: epsilon/k in K
- molar mass: g/mol
- energies: J/mol
- entropy: J/(mol K)

The constants are `R = 8.31446261815324 J/(mol K)` and the exact SI Avogadro
constant `N_A = 6.02214076e23 mol^-1`. The model is non-associating and
nonpolar; association and explicit polar terms are not included.

`Sres_J_mol_K` is the residual entropy obtained directly from the residual
Helmholtz energy at fixed molar density:
`Sres/R = -T*(partial ares/partial T)_rho,x - ares`.
This is the residual-entropy convention used by the supplied reference data.

## Loading

```julia
include("src/GrossPCSAFT.jl")
using .GrossPCSAFT
```

## Fixed-density pressure

```julia
p = evaluate_pressure(
    298.15, 411.0,
    [1.0], [1.0], [3.7039], [150.03],
    zeros(1, 1)
)
```

## Homogeneous state

```julia
s = evaluate_state(
    298.15, 1.0e6,
    [1.0], [1.0], [3.7039], [150.03], [16.0425],
    zeros(1, 1), "stable"
)
```

The phase selector is `"stable"`, `"vapor"`, or `"liquid"`. The returned object
contains molar and mass density, compressibility factor, residual Helmholtz
energy, residual enthalpy, residual entropy, fugacity coefficients, and a
`converged` flag.

## Binary mixture and bubble point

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

Inputs are checked for valid dimensions, positive thermodynamic parameters,
nonnegative composition, symmetry of `kij`, and its zero diagonal.
Compositions are normalized internally. Failed density or phase-equilibrium
calculations return `converged=false` rather than reporting the result as
valid.
# PCSAFT

This project is a self-contained Julia implementation of the original
Gross-Sadowski non-associating PC-SAFT equation of state for one- and
two-component systems. It uses only Julia Base and accepts explicit component
parameters rather than compound names.

## Units and conventions

Inputs and outputs use SI units:

- temperature: K
- pressure: Pa
- molar density: mol/m3
- mass density: kg/m3
- energy: J/mol
- entropy: J/(mol K)

`epsilon_K` is epsilon/k in kelvin. `sigma_A` is the one explicitly non-SI
input and is in angstrom.

The gas constant is `8.31446261815324 J/(mol K)`, and the Avogadro constant is
`6.02214076e23 mol^-1`. Association and polar contributions are outside this
project's scope.

`Ares_J_mol`, `Hres_J_mol`, and `Sres_J_mol_K` are residual properties at the
reported homogeneous state. In particular, residual entropy follows the
Helmholtz convention

`Sres = -R * (ares + T * (d ares/dT)_rho,x)`.

## Loading

From a Julia environment containing the project:

```julia
using PCSAFT
```

The source may also be loaded directly:

```julia
include("src/PCSAFT.jl")
using .PCSAFT
```

## Fixed-density pressure

```julia
r = evaluate_pressure(
    298.15,
    400.0,
    [1.0],
    [1.2414],
    [3.2992],
    [89.223],
    zeros(1, 1),
)

r.P_Pa
r.Z
r.Ares_J_mol
r.converged
```

## Homogeneous state

```julia
r = evaluate_state(
    298.15,
    2.0e6,
    [0.5, 0.5],
    [1.2414, 1.0],
    [3.2992, 3.7039],
    [89.223, 150.03],
    [28.0134, 16.0425],
    [0.0 0.03; 0.03 0.0],
    "stable",
)

r.rho_mol_m3
r.mass_density_kg_m3
r.Z
r.Ares_J_mol
r.Hres_J_mol
r.Sres_J_mol_K
r.lnphi
r.converged
```

The phase selector may be `"vapor"`, `"liquid"`, or `"stable"`. Vapor and
liquid select the lowest- and highest-density roots, respectively. Stable
selects the lower residual-Gibbs-energy mechanically stable root.

## Binary bubble point

```julia
r = bubble_point(
    423.15,
    [0.5, 0.5],
    [1.0, 2.0020],
    [3.7039, 3.6184],
    [150.03, 208.11],
    [16.0425, 44.0956],
    zeros(2, 2),
)

r.P_Pa
r.y_vapor
r.rho_liquid_mol_m3
r.rho_vapor_mol_m3
r.converged
```

Bubble points are obtained from component fugacity equality with normalized
vapor composition. States for which no physical density root or phase
equilibrium can be established return `converged=false` and NaN result fields.

Invalid dimensions, nonpositive temperatures or pressures, invalid
compositions, and nonsymmetric or nonzero-diagonal `kij` matrices raise a
clear argument error. No case-specific lookup tables or identifier-dependent
paths are used.
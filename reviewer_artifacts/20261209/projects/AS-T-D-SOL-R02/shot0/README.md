# PCSAFT.jl

A self-contained Julia implementation of the non-associating
Perturbed-Chain Statistical Associating Fluid Theory equation of state
described by Gross and Sadowski (2001).

The implementation supports pure fluids and binary mixtures. Association
and polar contributions are intentionally outside its scope. Component
parameters are always supplied explicitly; no compound database or
case-specific lookup is used.

## Interfaces

The entry file is `src/PCSAFT.jl`, and the module is `PCSAFT`.

```julia
include("src/PCSAFT.jl")
using .PCSAFT
```

### Homogeneous state

```julia
state = evaluate_state(
    110.0,                       # T, K
    1.5e5,                       # P, Pa
    [0.20, 0.80],                # mole fractions
    [1.2414, 1.0000],            # segment numbers
    [3.2992, 3.7039],            # segment diameters, angstrom
    [89.2230, 150.0300],         # epsilon/k, K
    [28.0134, 16.0425],          # molar masses, g/mol
    [0.0 0.030; 0.030 0.0],     # binary interaction matrix
    "liquid",
)
```

The phase selector is `"stable"`, `"vapor"`, or `"liquid"`. The result
contains molar density, mass density, `Z`, residual Helmholtz energy,
residual enthalpy, residual entropy, logarithmic fugacity coefficients,
and a convergence flag.

### Fixed-density pressure

```julia
result = evaluate_pressure(
    110.0,
    10000.0,                     # mol/m^3
    [0.20, 0.80],
    [1.2414, 1.0000],
    [3.2992, 3.7039],
    [89.2230, 150.0300],
    [0.0 0.030; 0.030 0.0],
)
```

### Binary bubble point

```julia
bubble = bubble_point(
    110.0,
    [0.20, 0.80],
    [1.2414, 1.0000],
    [3.2992, 3.7039],
    [89.2230, 150.0300],
    [28.0134, 16.0425],
    [0.0 0.030; 0.030 0.0],
)
```

The bubble result contains pressure, normalized vapor composition, liquid
and vapor molar densities, and a convergence flag.

## Units and conventions

External quantities use SI units:

- temperature: K
- pressure: Pa
- molar density: mol/m3
- mass density: kg/m3
- energy: J/mol
- entropy: J/(mol K)

`sigma_A` is the sole non-SI model input and is measured in angstrom.
`epsilon_K` means epsilon divided by Boltzmann's constant, in kelvin.

The gas constant is exactly the contract value
`8.31446261815324 J/(mol K)`. The exact SI Avogadro constant
`6.02214076e23 mol^-1` converts molar density to molecular number density
in inverse cubic angstrom.

`Ares_J_mol` and `Hres_J_mol` follow Appendix A of Gross and Sadowski.
`Sres_J_mol_K` is the constant-volume residual entropy,

```text
Sres/R = -T * (d ares_reduced/dT)_rho,x - ares_reduced,
```

which is the convention represented by the supplied public reference
values. Fugacity coefficients use
`ln(phi_i) = mu_i_res/(R*T) - ln(Z)`.

## Numerical behavior

Pressure roots are located over the physical packing-fraction interval
and refined by safeguarded bisection. Vapor and liquid requests select
the lowest- and highest-density roots. A stable request selects the root
with the lowest residual Gibbs energy.

The binary bubble calculation solves both component fugacity equalities.
It reports `converged = false` if no distinct liquid and vapor solution
can be established. Invalid dimensions, compositions, physical
parameters, or phase names raise clear argument errors.
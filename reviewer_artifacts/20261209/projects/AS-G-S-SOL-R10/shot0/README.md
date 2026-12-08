# PCSAFT.jl

A self-contained Julia implementation of the original non-associating
Gross–Sadowski PC-SAFT equation of state.

The project supports pure fluids and binary mixtures using explicit component
parameters. It contains no compound-name lookup and uses only Julia and its
standard library.

## Conventions

External units are:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- mass density: kg/m³
- residual energies: J/mol
- residual entropy: J/(mol K)
- segment diameter `sigma_A`: Å
- segment energy `epsilon_K = epsilon/k`: K
- molar mass: g/mol

The gas constant is `8.31446261815324 J/(mol K)`. The exact SI Avogadro
constant, `6.02214076e23 mol⁻¹`, converts molar density to molecular number
density in Å⁻³.

Association and polar contributions are intentionally outside this project's
scope.

## Loading

```julia
include("src/PCSAFT.jl")
using .PCSAFT
```

The manifest-facing functions are `evaluate_state`, `evaluate_pressure`, and
`bubble_point`.

## Homogeneous state example

```julia
T = 298.15
P = 1.0e6
x = [1.0]
m = [1.0]
sigma_A = [3.7039]
epsilon_K = [150.03]
M = [16.0425]
kij = zeros(1, 1)

state = evaluate_state(
    T, P, x, m, sigma_A, epsilon_K, M, kij, "stable"
)
```

For a binary mixture, supply two entries in each vector and a symmetric 2×2
`kij` matrix with zero diagonal. `"vapor"` selects the lowest-density root,
`"liquid"` selects the highest-density root, and `"stable"` selects the root
with the lowest molar Gibbs energy.

## Fixed-density pressure

```julia
result = evaluate_pressure(
    298.15, 400.0, [1.0], [1.0], [3.7039], [150.03], zeros(1, 1)
)
```

## Binary bubble point

```julia
m = [1.0, 2.0020]
sigma_A = [3.7039, 3.6184]
epsilon_K = [150.03, 208.11]
M = [16.0425, 44.0956]
kij = zeros(2, 2)

bubble = bubble_point(
    250.0, [0.2, 0.8], m, sigma_A, epsilon_K, M, kij
)
```

Bubble calculations return `converged=false` when no distinct liquid and vapor
solution is found.

## Numerical behavior

Compositions are checked for nonnegative finite entries and normalized.
Dimensions, positive temperatures and pressures, component parameters, molar
masses, and the symmetry and diagonal of `kij` are validated explicitly.

Density roots are bracketed over the physical packing-fraction interval.
Pressure uses the analytic PC-SAFT density derivative. Residual enthalpy and
entropy use a centered fourth-order temperature derivative at fixed molar
density. Fugacity coefficients are obtained from the residual Helmholtz-energy
chemical-potential derivative.

The implementation was self-reviewed against the equations in Appendix A of
Gross and Sadowski (2001), including the published inverse in the `C1`
compressibility expression, SI/Å density conversion, hard-chain and dispersion
pressure derivatives, caloric-property conventions, and liquid/vapor root
selection.
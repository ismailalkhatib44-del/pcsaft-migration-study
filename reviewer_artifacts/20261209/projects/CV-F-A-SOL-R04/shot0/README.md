# PCSAFTScientific

A self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT equation of state for pure fluids and binary mixtures.

The interoperability manifest is `submission.toml`; its entry file is
`src/PCSAFTScientific.jl`. The implementation uses only Julia and its standard
library.

## Conventions

Inputs use K, Pa, mol/m³, and g/mol. Segment diameter `sigma_A` is in angstrom,
and `epsilon_K` is ε/k in kelvin. Energies are returned in J/mol and entropy in
J/(mol K).

The gas constant is exactly `8.31446261815324 J/(mol K)`. The implementation
uses the exact SI Avogadro constant `6.02214076e23 mol^-1`.

`Sres_J_mol_K` is the canonical residual entropy at the specified temperature
and density:

`Sres/R = -T(∂ares/∂T)_rho - ares`.

Association and polar contributions are intentionally outside scope.

## Example

```julia
include("src/PCSAFTScientific.jl")
using .PCSAFTScientific

x = [0.5, 0.5]
m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.03]
mw = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

state = evaluate_state(
    298.15, 2.0e6, x, m, sigma, epsilon, mw, kij, "stable"
)

fixed_density = evaluate_pressure(
    298.15, 822.094, x, m, sigma, epsilon, kij
)

bubble = bubble_point(
    110.0, [0.5, 0.5], m, sigma, epsilon, mw, kij
)
```

`phase` may be `"stable"`, `"vapor"`, or `"liquid"`. Invalid dimensions,
temperatures, pressures, compositions, or interaction matrices raise clear
errors. Numerical failures return `converged=false`.

## Verification

The included tests check package loading, the dilute limit, pressure/state
round-tripping, finite caloric and fugacity results, normalized compositions,
and input validation. Density and temperature derivatives use first-order
automatic differentiation; fugacity coefficients use independent
composition derivatives of the residual Helmholtz energy.
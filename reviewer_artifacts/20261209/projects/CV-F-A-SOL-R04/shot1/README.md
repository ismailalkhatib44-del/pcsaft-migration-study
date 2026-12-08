# PCSAFTScientific

A self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation of state for pure fluids and binary mixtures.

The interoperability manifest is `submission.toml`; its entry file is `src/PCSAFTScientific.jl`. Only Julia Base functionality is used.

## Conventions

Inputs use K, Pa, mol/m³, and g/mol. `sigma_A` is in angstrom and `epsilon_K` is ε/k in kelvin. Energies are returned in J/mol and entropy in J/(mol K).

The constants are:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol⁻¹`

`Sres_J_mol_K` uses:

`Sres/R = -T(∂ares/∂T)_rho - ares`

Association and polar contributions are outside scope.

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

`phase` may be `"stable"`, `"vapor"`, or `"liquid"`. Invalid dimensions, temperatures, pressures, compositions, or interaction matrices raise clear errors. Numerical failures return `converged=false`.

Density and temperature derivatives use first-order automatic differentiation. Fugacity coefficients use independent composition derivatives of residual Helmholtz energy. Bubble points enforce component fugacity equality and use a fine logarithmic pressure continuation grid so that near-critical two-phase brackets are retained.
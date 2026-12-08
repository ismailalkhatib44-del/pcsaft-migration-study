# PCSAFTTitan.jl

A self-contained Julia implementation of the non-associating
Gross–Sadowski PC-SAFT equation of state for pure fluids and binary
mixtures. It uses only Julia Base and accepts explicit component
parameters; it contains no compound database or case-specific lookup.

## Conventions

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K).
`sigma_A` is in angstrom and `epsilon_K` is ε/k in kelvin. Molar masses
are supplied in g/mol. The implementation uses:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol⁻¹`
- Lorentz–Berthelot combining rules
- `epsilon_ij/k = sqrt(epsilon_i epsilon_j) * (1-kij)`
- a maximum packing fraction below 0.7404

Association and polar contributions are outside scope. Residual entropy
uses the same-temperature, same-density ideal-gas reference represented
by the supplied benchmark values.

## Usage

```julia
using PCSAFTTitan

m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.03]
mass = [28.0134, 16.0425]
x = [0.5, 0.5]
kij = [0.0 0.03; 0.03 0.0]

state = evaluate_state(
    298.15, 8.0e6, x, m, sigma, epsilon, mass, kij, "stable"
)

fixed_density = evaluate_pressure(
    298.15, 3400.0, x, m, sigma, epsilon, kij
)

bubble = bubble_point(
    110.0, [0.2, 0.8], m, sigma, epsilon, mass, kij
)
```

`evaluate_state` returns molar and mass density, compressibility factor,
residual Helmholtz energy, residual enthalpy, residual entropy, fugacity
coefficients, and a convergence flag. Phase selectors are `"stable"`,
`"vapor"`, and `"liquid"`.

`evaluate_pressure` returns pressure, compressibility factor, residual
Helmholtz energy, and a convergence flag at fixed molar density.

`bubble_point` returns pressure, normalized vapor composition, liquid
and vapor molar densities, and a convergence flag. Numerical failure to
find a distinct phase split is reported with `converged=false`.

The repair removes an undeclared `LinearAlgebra.diag` dependency from
input validation and keeps density-root scanning strictly below the
packing-fraction domain boundary. The implementation was checked
against the supplied Appendix A equations, universal coefficients,
dimensional pressure relation, thermodynamic identities, root
selection, composition normalization, and binary fugacity equality.
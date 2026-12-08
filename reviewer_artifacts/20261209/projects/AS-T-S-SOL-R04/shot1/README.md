# PCSAFTTitan.jl

A self-contained Julia implementation of the non-associating PC-SAFT equation of state from Gross and Sadowski (2001). It supports parameterized pure fluids and binary mixtures without compound-name lookup tables.

## Conventions

Inputs use K, Pa, mol/m³, g/mol, and angstrom for `sigma_A`. Outputs use SI units. `epsilon_K` is epsilon divided by Boltzmann's constant, in kelvin.

The implementation uses:

- `R = 8.31446261815324 J/(mol K)`
- exact SI Avogadro constant `N_A = 6.02214076e23 mol⁻¹`
- Lorentz-Berthelot combining rules
- `epsilon_ij = sqrt(epsilon_i*epsilon_j)*(1-kij)`
- Gross-Sadowski universal dispersion constants
- no association or polar contribution

`Ares_J_mol`, `Hres_J_mol`, and `Sres_J_mol_K` are residual properties relative to an ideal gas at the same temperature and molar density.

For pressure-based states, `"vapor"` chooses the lowest-density root, `"liquid"` the highest-density root, and `"stable"` minimizes residual Gibbs energy among available roots.

## Usage

```julia
include("src/PCSAFTTitan.jl")
using .PCSAFTTitan

m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.030]
molar_mass = [28.0134, 16.0425]
x = [0.2, 0.8]
kij = [0.0 0.03; 0.03 0.0]

state = evaluate_state(
    90.0, 1.5e5, x, m, sigma, epsilon, molar_mass, kij, "liquid"
)

fixed_density = evaluate_pressure(
    90.0, state.rho_mol_m3, x, m, sigma, epsilon, kij
)

bubble = bubble_point(
    110.0, [0.2, 0.8], m, sigma, epsilon, molar_mass, kij
)
```

Always inspect `converged`. Invalid dimensions, compositions, temperatures, pressures, or parameter values raise clear errors. A valid calculation that cannot locate the requested state or phase equilibrium returns `converged=false`.

The package depends only on Julia's `LinearAlgebra` standard library. The implementation follows equations A.3–A.31 of Gross and Sadowski, including dilute-limit behavior, pure-component reduction, symmetric mixing, pressure consistency, phase-root ordering, and residual Helmholtz, enthalpy, and entropy identities.
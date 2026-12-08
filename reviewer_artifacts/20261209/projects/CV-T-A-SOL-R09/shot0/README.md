# PCSAFTJulia

A self-contained Julia implementation of the non-associating
Gross–Sadowski PC-SAFT equation of state. It supports pure fluids and
binary mixtures using explicit component parameters.

No compound database or nonstandard Julia dependency is used.

## Conventions

Inputs use K, Pa, mol/m³, g/mol, and angstrom for `sigma_A`.
`epsilon_K` is epsilon divided by Boltzmann's constant, in kelvin.
The implementation uses:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol^-1`
- Lorentz–Berthelot combining rules with
  `epsilon_ij = sqrt(epsilon_i*epsilon_j)*(1-kij)`

`Sres_J_mol_K` is the residual Helmholtz entropy
`-(∂Ares/∂T)_V,n`. Association and polar terms are outside scope.

## Usage

```julia
include("src/PCSAFTJulia.jl")
using .PCSAFTJulia

m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.03]
mw = [28.0134, 16.0425]
x = [0.5, 0.5]
kij = [0.0 0.03; 0.03 0.0]

state = evaluate_state(
    298.15, 8.0e6, x, m, sigma, epsilon, mw, kij, "stable"
)

fixed_density = evaluate_pressure(
    298.15, state.rho_mol_m3, x, m, sigma, epsilon, kij
)

bubble = bubble_point(
    110.0, [0.5, 0.5], m, sigma, epsilon, mw, kij
)
```

`evaluate_state` returns molar and mass density, `Z`, residual Helmholtz
energy, enthalpy, entropy, fugacity coefficients, and a convergence
flag. `evaluate_pressure` evaluates the EOS at fixed molar density.
`bubble_point` solves component fugacity equality and returns pressure,
vapor composition, and both phase densities.

Density roots are bracketed over the physical packing-fraction range.
The stable root minimizes molar Gibbs energy among mechanically stable
roots; explicit vapor and liquid requests select the lowest and highest
stable roots respectively.
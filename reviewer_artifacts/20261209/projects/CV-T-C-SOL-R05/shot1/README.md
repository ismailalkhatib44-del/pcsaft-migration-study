# PCSAFTModern

A self-contained Julia implementation of the non-associating
Gross–Sadowski PC-SAFT equation of state for pure fluids and binary mixtures.

The package uses Julia Base only. Inputs are explicit component parameters;
association and polar contributions are outside scope.

## Units and conventions

- Temperature: K
- Pressure: Pa
- Molar density: mol/m³
- Mass density: kg/m³
- Residual energies: J/mol
- Residual entropy: J/(mol K)
- `sigma_A`: angstrom
- `epsilon_K`: epsilon divided by Boltzmann's constant, in K
- Molar mass: g/mol

The implementation uses:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol⁻¹`
- `epsilon_ij = sqrt(epsilon_i*epsilon_j)*(1-kij)`

`Sres_J_mol_K` is the residual entropy at fixed temperature and molar
volume, consistent with `Sres = -(∂Ares/∂T)_V,n`.

## Usage

```julia
include("src/PCSAFTModern.jl")
using .PCSAFTModern

m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.03]
molar_mass = [28.0134, 16.0425]
x = [0.5, 0.5]
kij = [0.0 0.03; 0.03 0.0]

state = evaluate_state(
    298.15, 8.0e6, x, m, sigma, epsilon, molar_mass, kij, "stable"
)

fixed_density = evaluate_pressure(
    298.15, 3400.0, x, m, sigma, epsilon, kij
)

bubble = bubble_point(
    110.0, [0.2, 0.8], m, sigma, epsilon, molar_mass, kij
)
```

`evaluate_state` accepts `"vapor"`, `"liquid"`, or `"stable"`. The stable
selector compares residual Gibbs departures among detected positive-density
roots. Failed root or phase-equilibrium calculations return
`converged = false` with non-finite result fields.

The equations, combining rules, and universal constants follow Gross and
Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260.
The implementation includes bracketed density-root refinement, residual
Helmholtz partial derivatives for fugacity coefficients, and centered
temperature derivatives for caloric departures.
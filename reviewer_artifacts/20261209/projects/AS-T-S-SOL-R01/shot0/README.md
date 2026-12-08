# PCSAFTTitan

A self-contained Julia implementation of the non-associating
Gross-Sadowski PC-SAFT equation of state for pure fluids and binary
mixtures. It uses only Julia Base facilities.

## Conventions

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K).
`sigma_A` is supplied in angstrom, `epsilon_K` means epsilon/k in K,
and molar masses are supplied in g/mol. The implementation uses

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol^-1`
- the Lorentz-Berthelot combining rules
- `epsilon_ij/k = sqrt(epsilon_i epsilon_j) * (1-kij)`

Association and polar contributions are not included.

`Sres_J_mol_K` is the residual entropy at the returned density,
consistent with `Ares/(RT)` and the fixed-volume temperature
derivative. `Hres_J_mol` includes the residual pressure contribution.

## Usage

```julia
include("src/PCSAFTTitan.jl")
using .PCSAFTTitan

T = 298.15
P = 1.0e6
x = [1.0]
m = [1.2414]
sigma = [3.2992]
epsilon = [89.223]
molar_mass = [28.0134]
kij = zeros(1, 1)

state = evaluate_state(
    T, P, x, m, sigma, epsilon, molar_mass, kij, "stable"
)

fixed_density = evaluate_pressure(
    T, state.rho_mol_m3, x, m, sigma, epsilon, kij
)
```

A binary example is:

```julia
x = [0.2, 0.8]
m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.03]
molar_mass = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

liquid = evaluate_state(
    110.0, 1.5e6, x, m, sigma, epsilon, molar_mass, kij, "liquid"
)

bubble = bubble_point(
    110.0, x, m, sigma, epsilon, molar_mass, kij
)
```

The phase selector accepts `"stable"`, `"vapor"`, or `"liquid"`.
The stable selector compares all located positive-pressure roots using
the residual Gibbs energy. Bubble-point calculations require positive
mole fractions for both components and report `converged=false` if no
distinct liquid-vapor solution is found.

The implementation follows the supplied Gross and Sadowski equations
for the hard-chain and dispersion Helmholtz contributions, pressure,
and fugacity coefficients. Density is solved in packing-fraction
space with bracketed roots. Caloric properties use centered
temperature derivatives at fixed molar density.
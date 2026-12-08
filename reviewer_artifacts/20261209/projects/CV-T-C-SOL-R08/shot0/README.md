# PCSAFT.jl

A self-contained Julia implementation of the non-associating perturbed-chain
SAFT equation of state from Gross and Sadowski (2001). It supports pure fluids
and binary mixtures using explicit component parameters.

Only Julia standard functionality is used. Association and polar terms are not
included.

## Units and conventions

Inputs and outputs use SI units:

- temperature: K
- pressure: Pa
- molar density: mol/m3
- mass density: kg/m3
- energy: J/mol
- entropy: J/(mol K)
- molar mass input: g/mol
- `sigma_A` is the sole exception and is supplied in angstrom
- `epsilon_K` means epsilon divided by Boltzmann's constant, in K

The implementation uses `R = 8.31446261815324 J/(mol K)` and the exact SI
Avogadro constant `N_A = 6.02214076e23 mol^-1`. `Sres_J_mol_K` is the residual
entropy evaluated at the state's temperature and molar volume, matching the
supplied reference convention.

## Usage

```julia
include("src/PCSAFT.jl")
using .PCSAFT

T = 298.15
P = 2.0e6
x = [0.5, 0.5]
m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.030]
molar_mass = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

state = evaluate_state(
    T, P, x, m, sigma, epsilon, molar_mass, kij, "stable"
)

fixed_density = evaluate_pressure(
    T, 800.0, x, m, sigma, epsilon, kij
)

bubble = bubble_point(
    110.0, [0.2, 0.8], m, sigma, epsilon, molar_mass, kij
)
```

`evaluate_state` accepts `"stable"`, `"vapor"`, or `"liquid"`. The stable root
is selected by the lowest residual Gibbs departure among all density roots.
Invalid inputs raise an `ArgumentError` or `DimensionMismatch`. Numerical
failures return `converged=false` and NaN scalar results.

The implementation was self-reviewed against the supplied Gross-Sadowski
equations, including the hard-chain and dispersion contributions, one-fluid
mixing rules, density-root selection, residual-property temperature
derivatives, fugacity coefficients, and binary fugacity-equality conditions.
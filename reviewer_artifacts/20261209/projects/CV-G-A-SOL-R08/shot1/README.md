# PCSAFTGross.jl

A self-contained Julia implementation of the original non-associating
Gross–Sadowski PC-SAFT equation of state. It supports pure fluids and binary
mixtures using explicit component parameters. Association and polar terms are
outside the model scope.

The implementation uses only Julia standard functionality and the constants:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol^-1`

## Units and parameters

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K).
`sigma_A` is the sole non-SI input and is expressed in angstrom.
`epsilon_K` means epsilon divided by Boltzmann's constant, in kelvin.
Molar masses are supplied in g/mol.

Compositions are sum-normalized. `kij` must be symmetric with a zero diagonal.
The implementation rejects invalid dimensions, nonpositive state variables,
and invalid model parameters.

## Usage

```julia
include("src/PCSAFTGross.jl")
using .PCSAFTGross

m = [1.0]
sigma = [3.7039]
epsilon = [150.03]
mw = [16.0425]
kij = zeros(1, 1)

state = evaluate_state(
    298.15, 1.0e6, [1.0], m, sigma, epsilon, mw, kij, "stable"
)

fixed_density = evaluate_pressure(
    298.15, 411.0, [1.0], m, sigma, epsilon, kij
)
```

A binary bubble point is evaluated as follows:

```julia
m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.03]
mw = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

bubble = bubble_point(
    110.0, [0.5, 0.5], m, sigma, epsilon, mw, kij
)
```

`evaluate_state` accepts `"stable"`, `"vapor"`, or `"liquid"` as its phase
selector. It returns molar density, compressibility factor, residual Helmholtz
energy, residual enthalpy, constant-density residual entropy, fugacity
coefficients, their logarithms, and a convergence flag.

`evaluate_pressure` returns pressure, compressibility factor, residual
Helmholtz energy, and a convergence flag.

`bubble_point` returns pressure, normalized vapor composition, liquid and
vapor molar densities, and a convergence flag.

The equations follow Gross and Sadowski, *Ind. Eng. Chem. Res.* **40**
(2001), 1244–1260. Density roots are bracketed within the physical packing
fraction range; stable-root selection compares residual Gibbs energies.
Fugacity and caloric derivatives are evaluated from the residual Helmholtz
energy with high-order finite differences.
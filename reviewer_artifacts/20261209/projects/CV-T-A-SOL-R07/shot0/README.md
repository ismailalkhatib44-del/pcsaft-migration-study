# PCSAFTTitan

A self-contained Julia implementation of the non-associating
Gross–Sadowski PC-SAFT equation of state. It supports explicit
one- and two-component parameters, homogeneous states, fixed-density
pressure calculations, fugacity coefficients, and binary bubble points.

Only Julia standard functionality is used.

## Conventions

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K).
`sigma_A` is supplied in angstrom, `epsilon_K` is epsilon/kB in kelvin,
and molar masses are supplied in g/mol. The implementation uses

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol^-1`
- Lorentz–Berthelot combining rules with `epsilon_ij =
  sqrt(epsilon_i*epsilon_j)*(1-kij)`.

Association and polar contributions are outside scope. `Sres_J_mol_K`
is the fixed-volume residual entropy `-d(Ares)/dT` at constant molar
density and composition, consistent with the supplied reference
property convention.

## Usage

```julia
include("src/PCSAFTTitan.jl")
using .PCSAFTTitan

m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.03]
mw = [28.0134, 16.0425]
x = [0.5, 0.5]
kij = [0.0 0.03; 0.03 0.0]

state = evaluate_state(
    298.15, 8.0e6, x, m, sigma, epsilon, mw, kij, "stable"
)

fixed_rho = evaluate_pressure(
    298.15, 3431.49, x, m, sigma, epsilon, kij
)

bubble = bubble_point(
    110.0, [0.5, 0.5], m, sigma, epsilon, mw, kij
)
```

`phase` may be `"stable"`, `"vapor"`, or `"liquid"`. Invalid inputs
raise clear argument or dimension errors. Numerically unsuccessful
state and bubble calculations return `converged=false` and non-finite
placeholder outputs rather than presenting an unconverged result as
valid.

The implementation follows the equations and universal coefficients
in Gross and Sadowski (2001), including temperature-dependent segment
diameters, the hard-chain reference contribution, second-order
dispersion contribution, and thermodynamic fugacity relation.
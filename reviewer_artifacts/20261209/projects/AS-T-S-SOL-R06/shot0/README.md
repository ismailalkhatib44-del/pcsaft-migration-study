# PCSAFTTitan

A self-contained Julia implementation of the non-associating PC-SAFT equation of state from Gross and Sadowski (2001). It supports pure fluids and binary mixtures using explicit component parameters.

Only Julia standard-library functionality is used. Association and polar contributions are intentionally outside scope.

## Units and conventions

Inputs and outputs use SI units except `sigma_A`, which is supplied in angstrom:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- mass density: kg/m³
- molar energies: J/mol
- molar entropy: J/(mol K)
- molar mass input: g/mol
- `epsilon_K`: epsilon/k in K

The gas constant is `8.31446261815324 J/(mol K)`, and the Avogadro constant is `6.02214076e23 mol^-1`.

`Ares_J_mol` is the residual Helmholtz energy. `Hres_J_mol` follows the PC-SAFT Helmholtz temperature derivative and `Z - 1` contribution. `Sres_J_mol_K` is the residual entropy obtained from the constant-volume Helmholtz derivative, matching the supplied reference convention.

## Example

```julia
include("src/PCSAFTTitan.jl")
using .PCSAFTTitan

T = 298.15
P = 1.0e6
x = [0.5, 0.5]
m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.030]
mw = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

state = evaluate_state(T, P, x, m, sigma, epsilon, mw, kij, "stable")
fixed = evaluate_pressure(T, state.rho_mol_m3, x, m, sigma, epsilon, kij)
bubble = bubble_point(110.0, x, m, sigma, epsilon, mw, kij)
```

Valid phase selectors are `"stable"`, `"vapor"`, and `"liquid"`. The stable selector compares the residual Gibbs energy of all located density roots. Phase-specific selectors return the lowest- or highest-density root, allowing metastable vapor and liquid calculations needed for phase equilibrium.

All routines validate dimensions, composition normalization, parameter positivity, and the symmetry and diagonal of `kij`. Numerically unsuccessful valid-state calculations return `converged=false` and non-finite scalar results rather than silently presenting a failed solve as physical.
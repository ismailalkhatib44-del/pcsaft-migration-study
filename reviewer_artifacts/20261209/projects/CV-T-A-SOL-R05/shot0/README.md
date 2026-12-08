# TitanPCSAFT.jl

A self-contained Julia implementation of the non-associating
Gross–Sadowski PC-SAFT equation of state. It supports pure fluids,
binary mixtures, explicit symmetric binary interaction parameters,
fixed-density pressure calculations, phase-root selection, fugacity
coefficients, residual caloric properties, and binary bubble points.

Only Julia Base and standard-library test tooling are used.

## Units and conventions

Inputs and outputs use SI units except `sigma_A`, which is in angstrom:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- mass density: kg/m³
- energy: J/mol
- entropy: J/(mol K)
- molar mass input: g/mol
- `epsilon_K`: epsilon divided by Boltzmann's constant, in K

The implementation uses `R = 8.31446261815324 J/(mol K)` and the exact
SI Avogadro constant `N_A = 6.02214076e23 mol⁻¹`.

`Sres_J_mol_K` is the constant-volume residual entropy
`-∂Ares/∂T|rho,x`, matching the supplied public reference convention.
Association and polar contributions are intentionally outside scope.

## Usage

```julia
using TitanPCSAFT

T = 298.15
P = 2.0e6
x = [0.5, 0.5]
m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.03]
mw = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

state = evaluate_state(T, P, x, m, sigma, epsilon, mw, kij, "stable")
pressure = evaluate_pressure(T, state.rho_mol_m3, x, m, sigma, epsilon, kij)
bubble = bubble_point(110.0, [0.5, 0.5], m, sigma, epsilon, mw, kij)
```

Valid phase selectors are `"stable"`, `"vapor"`, and `"liquid"`.
Invalid dimensions, compositions, temperatures, pressures, parameter
values, or interaction matrices raise clear argument errors.
Numerical failures return `converged=false` and NaN-valued properties.

The included tests check package loading, the dilute-gas limit,
fixed-density pressure consistency, finite fugacity coefficients, and
mass-density conversion.
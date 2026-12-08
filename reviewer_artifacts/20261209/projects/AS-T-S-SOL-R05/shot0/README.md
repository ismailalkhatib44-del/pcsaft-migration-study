# TitanPCSAFT

A self-contained Julia implementation of the non-associating PC-SAFT
equation of state described by Gross and Sadowski (2001). It supports
pure fluids and binary mixtures with explicit component parameters.

Only Julia standard functionality is used.

## Units and conventions

Inputs and outputs use SI units except for `sigma_A`, which is supplied
in angstrom:

- temperature: K
- pressure: Pa
- molar density: mol/m3
- mass density: kg/m3
- energy: J/mol
- entropy: J/(mol K)
- molar mass input: g/mol
- `epsilon_K`: epsilon divided by Boltzmann's constant, in K

The implementation uses `R = 8.31446261815324 J/(mol K)` and the exact
SI Avogadro constant `N_A = 6.02214076e23 mol^-1`.

`Ares_J_mol` is the residual molar Helmholtz energy. `Hres_J_mol`
follows `hres/(RT) = -T*(d ares/dT)_rho,x + Z - 1`.
`Sres_J_mol_K` is the residual entropy relative to an ideal gas at the
same temperature and molar density:
`Sres/R = -T*(d ares/dT)_rho,x - ares`.

Association and polar contributions are intentionally outside scope.

## Usage

```julia
include("src/TitanPCSAFT.jl")
using .TitanPCSAFT

T = 298.15
P = 8.0e6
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
    T, state.rho_mol_m3, x, m, sigma, epsilon, kij
)

bubble = bubble_point(
    110.0, [0.2, 0.8], m, sigma, epsilon, molar_mass, kij
)
```

`evaluate_state` accepts `"stable"`, `"vapor"`, or `"liquid"`. The
stable selection compares the Gibbs energy of all density roots.
Unsuccessful iterative calculations return `converged=false` and
non-finite result fields. Invalid dimensions, compositions, parameters,
or nonpositive state variables raise clear argument errors.

The implementation was self-reviewed against the supplied PC-SAFT
Appendix A equations, universal coefficient table, SI conversions, pure
and mixture parameter conventions, density-root selection, fugacity
definition, and binary fugacity-equality formulation.
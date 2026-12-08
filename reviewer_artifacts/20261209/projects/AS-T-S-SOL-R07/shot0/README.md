# PCSAFT.jl

A self-contained Julia implementation of the non-associating perturbed-chain
SAFT equation of state of Gross and Sadowski (2001). It supports pure fluids,
binary mixtures, density roots, fugacity coefficients, residual properties,
and binary isothermal bubble points. Only the Julia standard library is used.

## Conventions

Inputs and outputs use SI units:

- temperature: K
- pressure: Pa
- molar density: mol/m3
- mass density: kg/m3
- energy: J/mol
- entropy: J/(mol K)
- molar mass input: g/mol
- `sigma_A`: angstrom

`epsilon_K` means epsilon/kB in kelvin. `kij` is a symmetric matrix with a zero
diagonal. The implementation uses `R = 8.31446261815324 J/(mol K)` and the exact
SI Avogadro constant `6.02214076e23 mol^-1`.

`Sres_J_mol_K` is the entropy departure relative to an ideal gas at the same
temperature and molar density, matching the supplied public reference data.
Association and polar contributions are outside the project scope.

## Example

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
    T, state.rho_mol_m3, x, m, sigma, epsilon, kij
)

bubble = bubble_point(
    110.0, x, m, sigma, epsilon, molar_mass, kij
)
```

The phase selector accepts `"stable"`, `"vapor"`, or `"liquid"`. Stable-root
selection compares the homogeneous Gibbs energies of all detected density
roots. Invalid dimensions, compositions, or thermodynamic inputs raise
`ArgumentError` or `DimensionMismatch`. Numerical failures are reported with
`converged = false`.
# PCSAFT.jl

A self-contained Julia implementation of the non-associating
Perturbed-Chain SAFT equation of state of Gross and Sadowski (2001).
It supports pure fluids, binary mixtures, fixed-density pressure,
density-root selection, fugacity coefficients, residual properties,
and binary isothermal bubble points. Only Julia Base functionality is
used.

## Units and conventions

External inputs and outputs use SI units:

- temperature: K
- pressure: Pa
- molar density: mol/m3
- mass density: kg/m3
- energy: J/mol
- entropy: J/(mol K)
- molar-mass input: g/mol

`sigma_A` is the sole non-SI input and is specified in angstrom.
`epsilon_K` is epsilon/kB in kelvin. `kij` must be symmetric with a
zero diagonal.

The constants are:

- `R_GAS = 8.31446261815324 J/(mol K)`
- `AVOGADRO = 6.02214076e23 mol^-1`

Association and polar contributions are outside scope.

## Loading

```julia
include("src/PCSAFT.jl")
using .PCSAFT
```

The evaluator entry points are declared in `submission.toml`.

## Example

```julia
T = 298.15
P = 2.0e6
x = [0.5, 0.5]
m = [1.2414, 1.0]
sigma_A = [3.2992, 3.7039]
epsilon_K = [89.223, 150.030]
molar_mass = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

state = evaluate_state(
    T, P, x, m, sigma_A, epsilon_K,
    molar_mass, kij, "stable"
)

fixed_density = evaluate_pressure(
    T, state.rho_mol_m3, x, m,
    sigma_A, epsilon_K, kij
)

bubble = bubble_point(
    110.0, x, m, sigma_A, epsilon_K,
    molar_mass, kij
)
```

The phase selector accepts `"stable"`, `"vapor"`, or `"liquid"`.
Invalid dimensions, nonpositive thermodynamic inputs, nonsymmetric
interaction matrices, and invalid compositions raise clear errors.
Numerical failures are returned with `converged = false`.
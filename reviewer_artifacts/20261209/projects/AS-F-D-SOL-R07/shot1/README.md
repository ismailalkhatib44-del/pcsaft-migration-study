# PCSAFT.jl

A self-contained Julia implementation of the original Gross–Sadowski
non-associating PC-SAFT equation of state for one- and two-component
systems.

The implementation uses only Julia Base. Association and polar terms are
not included.

## Units and constants

Inputs and outputs use SI units:

- temperature: K
- pressure: Pa
- molar density: mol/m3
- residual energies: J/mol
- residual entropy: J/(mol K)
- molar mass input: g/mol

The sole non-SI model input is `sigma_A`, in angstrom.

The implementation uses:

- `R = 8.31446261815324 J/(mol K)`
- `N_AV = 6.02214076e23 mol^-1`

Component vectors share a common order. `kij` must be symmetric with a
zero diagonal.

`Sres_J_mol_K` is the residual entropy evaluated from the residual
Helmholtz energy at fixed molar density:

`Sres/R = -T * (∂(Ares/(RT))/∂T)_rho - Ares/(RT)`.

## Fixed-density pressure

```julia
using PCSAFT

T = 298.15
rho = 411.0
x = [1.0]
m = [1.0]
sigma = [3.7039]
epsilon = [150.03]
kij = zeros(1, 1)

result = evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)
```

The result contains `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

## Homogeneous state

```julia
molar_mass = [16.0425]

state = evaluate_state(
    T, 1.0e6, x, m, sigma, epsilon, molar_mass, kij, "stable"
)
```

The phase selector is `"stable"`, `"vapor"`, or `"liquid"`. The result
contains:

- `rho_mol_m3`
- `Z`
- `Ares_J_mol`
- `Hres_J_mol`
- `Sres_J_mol_K`
- `lnphi`
- `converged`

When multiple mechanically stable density roots exist, `"vapor"` chooses
the lowest-density root, `"liquid"` the highest-density root, and
`"stable"` compares their molar Gibbs energies.

## Binary state

```julia
T = 298.15
P = 2.0e6
x = [0.5, 0.5]
m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.03]
molar_mass = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

state = evaluate_state(
    T, P, x, m, sigma, epsilon, molar_mass, kij, "stable"
)
```

## Binary bubble point

```julia
bubble = bubble_point(
    T, x, m, sigma, epsilon, molar_mass, kij
)
```

The result contains `P_Pa`, normalized `y_vapor`,
`rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`.

Invalid dimensions, nonpositive thermodynamic inputs, invalid
compositions, or invalid interaction matrices raise `ArgumentError` or
`DimensionMismatch`. Numerical failures are reported with
`converged = false`.
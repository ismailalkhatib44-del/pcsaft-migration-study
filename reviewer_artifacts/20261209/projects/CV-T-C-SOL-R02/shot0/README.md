# PCSAFT.jl

A self-contained Julia implementation of the non-associating
Gross–Sadowski PC-SAFT equation of state for pure fluids and binary
mixtures. It uses only Julia Base and accepts explicit component
parameters.

## Units and conventions

Inputs and outputs use SI units except `sigma_A`, which is in angstrom.

- Temperature: K
- Pressure: Pa
- Molar density: mol/m³
- Mass density: kg/m³
- Energies: J/mol
- Entropy: J/(mol K)
- `epsilon_K`: epsilon divided by Boltzmann's constant, in K
- `molar_mass_g_mol`: g/mol

Constants are `R = 8.31446261815324 J/(mol K)` and
`N_A = 6.02214076e23 mol^-1`. The returned residual entropy uses the
same-temperature, same-density ideal-gas reference used by the supplied
benchmarks. Association and polar terms are intentionally outside scope.

## Loading

```julia
include("src/PCSAFT.jl")
using .PCSAFT
```

## Homogeneous state

```julia
T = 298.15
P = 1.0e6
x = [1.0]
m = [1.0]
sigma = [3.7039]
epsilon = [150.03]
M = [16.0425]
kij = zeros(1, 1)

s = evaluate_state(T, P, x, m, sigma, epsilon, M, kij, "stable")
```

The result contains molar and mass density, `Z`, residual Helmholtz
energy, residual enthalpy, residual entropy, logarithmic fugacity
coefficients, and a convergence flag. `"vapor"` and `"liquid"` select
the lowest- and highest-density roots; `"stable"` selects the root with
the lowest molar Gibbs energy.

## Fixed-density pressure

```julia
p = evaluate_pressure(T, 400.0, x, m, sigma, epsilon, kij)
```

This returns pressure, compressibility factor, residual Helmholtz
energy, and convergence status.

## Binary bubble point

```julia
xL = [0.2, 0.8]
m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.03]
M = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

b = bubble_point(110.0, xL, m, sigma, epsilon, M, kij)
```

The bubble result contains pressure, normalized vapor composition, both
molar densities, and a convergence flag. Failure to find distinct
coexisting roots is reported with `converged=false`.

The implementation validates dimensions, compositions, positive
thermodynamic inputs, and symmetric zero-diagonal interaction matrices.
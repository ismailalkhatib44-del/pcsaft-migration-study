# TitanPCSAFT

TitanPCSAFT is a self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation of state. It supports pure fluids, binary mixtures, fixed-density calculations, fugacity coefficients, and binary isothermal bubble points using explicit component parameters.

Only Julia standard functionality is used. Association and polar terms are outside scope.

## Units and constants

External quantities use SI units:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- molar mass input: g/mol
- residual energies: J/mol
- residual entropy: J/(mol K)

The sole non-SI parameter is `sigma_A`, in angstrom. `epsilon_K` denotes epsilon/kB in kelvin.

Constants:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol^-1`

`Sres_J_mol_K` uses the fixed-temperature, fixed-volume ideal-gas reference convention represented by the supplied reference states:

`Sres/R = -T*(∂a_res/∂T)_rho,x - a_res`.

## Loading

```julia
using Pkg
Pkg.activate(".")
using TitanPCSAFT
```

## Homogeneous state

```julia
T = 298.15
P = 2.0e6
x = [0.5, 0.5]
m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.03]
mw = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

s = evaluate_state(
    T, P, x, m, sigma, epsilon, mw, kij, "stable"
)
```

Use `"vapor"` or `"liquid"` to select an outer density root explicitly. The returned object contains molar density, compressibility factor, residual Helmholtz energy, residual enthalpy, residual entropy, fugacity coefficients, and a `converged` flag.

## Fixed-density pressure

```julia
p = evaluate_pressure(
    T, 1000.0, x, m, sigma, epsilon, kij
)
```

## Binary bubble point

```julia
b = bubble_point(
    110.0, [0.5, 0.5], m, sigma, epsilon, mw, kij
)
```

The bubble solver permits a valid single-root vapor composition while requiring the final vapor density to remain distinctly below the liquid density.

Inputs are checked for compatible dimensions, positive physical parameters, normalized nonnegative compositions, symmetric `kij`, and zero `kij` diagonal. Failed numerical calculations return `converged = false`.
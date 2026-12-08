# GrossPCSAFT

A self-contained Julia implementation of the non-associating
Gross–Sadowski (2001) PC-SAFT equation of state. It supports pure fluids,
binary mixtures, fixed-density pressure calculations, homogeneous states,
and binary isothermal bubble points.

Only Julia standard functionality is used. Inputs are explicit component
parameters rather than compound names.

## Conventions

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K).
`sigma_A` is supplied in ångström, `epsilon_K` is epsilon/k in kelvin, and
molar masses are supplied in g/mol. The implementation uses

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol^-1`
- maximum accepted segment packing fraction `0.7404`

Residual Helmholtz energy is the molar residual Helmholtz energy. Residual
enthalpy and entropy use the constant-density temperature derivative and
the pressure-variable residual convention in Appendix A of Gross and
Sadowski.

## Example

```julia
using GrossPCSAFT

T = 298.15
P = 1.0e6
x = [1.0]
m = [1.0]
sigma = [3.7039]
epsilon = [150.03]
mw = [16.0425]
kij = zeros(1, 1)

state = evaluate_state(T, P, x, m, sigma, epsilon, mw, kij, "stable")
fixed = evaluate_pressure(T, 411.0, x, m, sigma, epsilon, kij)
```

For a binary bubble point:

```julia
x = [0.4, 0.6]
m = [1.0, 2.0020]
sigma = [3.7039, 3.6184]
epsilon = [150.03, 208.11]
mw = [16.0425, 44.0956]
kij = zeros(2, 2)

bubble = bubble_point(300.0, x, m, sigma, epsilon, mw, kij)
```

All compositions are sum-normalized. Invalid dimensions, nonpositive
thermodynamic inputs, nonsymmetric `kij`, and nonzero `kij` diagonals raise
clear errors. Numerical failures return `converged = false`.

The implementation was self-reviewed against the supplied Fortran
expressions and the paper's Appendix A, including the published dispersion
coefficient table, pressure identity, dilute-density behavior, density-root
selection, fugacity definition, and residual-property identities.
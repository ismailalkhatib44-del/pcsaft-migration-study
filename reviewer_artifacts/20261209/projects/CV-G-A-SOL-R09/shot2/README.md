# GrossPCSAFT

A self-contained Julia implementation of the non-associating Gross–Sadowski
(2001) PC-SAFT equation of state for pure fluids and binary mixtures.

The implementation uses only Julia Base. External units are K, Pa, mol/m³,
kg/m³, J/mol, and J/(mol K). Segment diameters are supplied in Å and energy
parameters as `epsilon/k` in K. The constants are
`R = 8.31446261815324 J/(mol K)` and
`N_A = 6.02214076e23 mol^-1`.

## Loading

```julia
include("src/GrossPCSAFT.jl")
using .GrossPCSAFT
```

## Example

```julia
T = 298.15
P = 2.0e6
x = [0.5, 0.5]
m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.03]
mw = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

state = evaluate_state(T, P, x, m, sigma, epsilon, mw, kij, "stable")
fixed = evaluate_pressure(T, state.rho_mol_m3, x, m, sigma, epsilon, kij)
bubble = bubble_point(110.0, [0.5, 0.5], m, sigma, epsilon, mw, kij)
```

`evaluate_state` accepts `"stable"`, `"vapor"`, or `"liquid"`. Vapor and
liquid select the lowest- and highest-density pressure roots. Stable selects
the root with the lowest residual Gibbs energy.

Inputs are checked for dimensions, positivity, composition validity,
symmetric binary interactions, and zero interaction diagonals. Failed
numerical calculations are returned with `converged=false`.

Pressure and residual Helmholtz energy follow the analytical Appendix A
expressions. Fugacity coefficients are obtained from thermodynamic
mole-number derivatives at fixed temperature and volume. Residual enthalpy
uses the temperature derivative of residual Helmholtz energy and the
compressibility contribution. `Sres_J_mol_K` is the residual entropy at the
specified density and temperature,
`Sres/R = -T*(∂a_res/∂T)_rho,x - a_res`. Bubble points enforce equality of
component fugacities between distinct liquid and vapor roots.

The interoperability manifest is `submission.toml`; the entry file is
`src/GrossPCSAFT.jl`.
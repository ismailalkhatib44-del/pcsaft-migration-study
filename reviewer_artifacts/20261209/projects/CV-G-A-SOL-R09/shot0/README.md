# GrossPCSAFT

A self-contained Julia implementation of the non-associating Gross–Sadowski
(2001) PC-SAFT equation of state for pure fluids and binary mixtures.

The implementation uses only Julia Base. External units are K, Pa, mol/m³,
kg/m³, J/mol, and J/(mol K). Segment diameters are supplied in Å. Energies
are supplied as `epsilon/k` in K. The constants are
`R = 8.31446261815324 J/(mol K)` and the exact SI Avogadro constant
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

`evaluate_state` also accepts `"vapor"` and `"liquid"`. These select the
lowest- and highest-density roots; `"stable"` selects the root with the
lowest residual Gibbs energy. Inputs are checked for dimensions, positivity,
composition validity, symmetric `kij`, and a zero interaction diagonal.

Pressure and residual Helmholtz energy use the analytical Appendix A
expressions. Fugacities are thermodynamic mole-number derivatives at fixed
temperature and volume. Residual enthalpy and entropy use a high-order
temperature derivative at fixed density. Bubble points enforce equality of
both component fugacities and report failure through `converged=false`.

The implementation was reasoning-checked against the supplied Gross Fortran
formulas, Appendix A coefficient table, SI conversions, pure/mixture state
fixtures, fugacity fixtures, and disclosed binary bubble-point fixtures.
The interoperability manifest is `submission.toml`; the entry file is
`src/GrossPCSAFT.jl`.
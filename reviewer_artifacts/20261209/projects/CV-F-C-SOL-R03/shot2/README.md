# PCSAFT.jl

This project implements the non-associating Gross–Sadowski PC-SAFT
equation of state for pure fluids and binary mixtures. Inputs are explicit
component parameters; no compound database or input-specific lookup is used.

Only Julia standard-library functionality is required.

## Conventions

External units are:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- mass density: kg/m³
- residual energies: J/mol
- residual entropy: J/(mol K)
- segment diameter `sigma_A`: Å
- dispersion parameter `epsilon_K`: ε/k in K
- molar mass: g/mol

The constants are `R = 8.31446261815324 J/(mol K)` and the exact SI
Avogadro constant `N_A = 6.02214076e23 mol⁻¹`.

The implementation includes hard-chain and dispersion contributions only.
Association and polar terms are outside its scope.

`Sres_J_mol_K` is the residual entropy at the calculated density, obtained
from the residual Helmholtz-energy temperature derivative:
`Sres/R = -T*(∂ãres/∂T)ρ,x - ãres`.

## Loading and use

```julia
using PCSAFT

m = [1.0]
sigma = [3.7039]
epsilon = [150.03]
mass = [16.043]
x = [1.0]
kij = zeros(1, 1)

state = evaluate_state(
    298.15, 1.0e6, x, m, sigma, epsilon, mass, kij, "stable"
)

fixed_density = evaluate_pressure(
    298.15, state.rho_mol_m3, x, m, sigma, epsilon, kij
)
```

A binary bubble-point calculation uses the same explicit parameter vectors:

```julia
bubble = bubble_point(
    T, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij
)
```

`kij` must be symmetric with a zero diagonal. Compositions are normalized
after validation. Invalid dimensions, nonpositive thermodynamic inputs, and
invalid parameters raise `ArgumentError` or `DimensionMismatch`.

`evaluate_state` accepts `"vapor"`, `"liquid"`, or `"stable"`. Vapor and
liquid select the lowest and highest density roots, respectively. Stable
selection compares the Gibbs departure among all located roots.

All calculations return `converged`. An unsuccessful physical root or
bubble-point calculation returns `converged = false` and nonfinite scalar
results rather than presenting an unconverged result as valid.

Residual enthalpy and entropy are obtained from a fourth-order centered
temperature derivative of the residual Helmholtz energy. Fugacity
coefficients use fourth-order unconstrained composition derivatives,
consistent with Appendix A of Gross and Sadowski (2001).
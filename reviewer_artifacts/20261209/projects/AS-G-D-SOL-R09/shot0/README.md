# PCSAFT

A self-contained Julia implementation of the original, non-associating
Gross–Sadowski perturbed-chain SAFT equation of state. It supports pure
fluids and binary mixtures and uses no external packages.

## Conventions

External quantities use:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- mass density: kg/m³
- energy: J/mol
- entropy: J/(mol K)
- `sigma_A`: Å
- `epsilon_K`: epsilon divided by Boltzmann's constant, in K
- `molar_mass_g_mol`: g/mol

The implementation uses
`R = 8.31446261815324 J/(mol K)` and the exact SI Avogadro constant
`N_A = 6.02214076e23 mol^-1`. Molecular number densities used internally
are in Å⁻³.

The model includes hard-sphere, hard-chain, and dispersion contributions.
Association and polar terms are intentionally outside scope. Residual
enthalpy and entropy follow Appendix A of Gross and Sadowski (2001).
Fugacity coefficients are thermodynamic derivatives of the extensive
residual Helmholtz energy.

## Loading

```julia
using PCSAFT
```

Alternatively, include `src/PCSAFT.jl` and import the local module.

## Fixed-density pressure

```julia
T = 300.0
rho = 1000.0
x = [0.4, 0.6]
m = [1.0, 2.002]
sigma = [3.7039, 3.6184]
epsilon = [150.03, 208.11]
kij = [0.0 0.0; 0.0 0.0]

result = evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)
```

The result provides `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

## Homogeneous state

```julia
mass = [16.0425, 44.0956]

state = evaluate_state(
    423.15, 8.0e6, [0.5, 0.5],
    m, sigma, epsilon, mass, kij, "stable"
)
```

The phase selector may be `"stable"`, `"vapor"`, or `"liquid"`. Returned
fields include molar and mass density, `Z`, residual Helmholtz energy,
residual enthalpy, residual entropy, `phi`, `lnphi`, and `converged`.

The vapor selector chooses the lowest-density pressure root, the liquid
selector chooses the highest-density root, and stable selection minimizes
the residual Gibbs energy among the roots.

## Binary bubble point

```julia
bubble = bubble_point(
    300.0, [0.3, 0.7],
    m, sigma, epsilon, mass, kij
)
```

The result provides `P_Pa`, normalized `y_vapor`,
`rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`. A false
convergence flag indicates that no distinct, fugacity-matched liquid and
vapor solution was found in the physical packing-fraction range.

Inputs with incompatible dimensions, nonpositive thermodynamic
parameters, invalid compositions, or a nonsymmetric/nonzero-diagonal
`kij` raise an `ArgumentError` or `DimensionMismatch`.
# PCSAFT

Self-contained Julia implementation of the non-associating Perturbed-Chain
SAFT equation of state described by Gross and Sadowski (2001).

Only Julia standard functionality is used. The model accepts explicit component
parameters and supports pure fluids and binary mixtures.

## Units

External inputs use:

- temperature: `T_K` in K;
- pressure: `P_Pa` in Pa;
- molar density: mol/m³;
- segment diameter: `sigma_A` in Å;
- segment energy: `epsilon_K` in K;
- molar mass: g/mol;
- returned energies: J/mol;
- returned entropy: J/(mol K);
- returned mass density: kg/m³.

The implementation uses:

- `R = 8.31446261815324 J/(mol K)`;
- `N_A = 6.02214076e23 mol⁻¹`;
- `k_B = R/N_A`.

Residual entropy is reported in the fixed-density convention:
`Sres/R = -Ares/(RT) - T*d(Ares/(RT))/dT` at fixed density and composition.

The binary-interaction matrix must be symmetric, have zero diagonal, and use
the same component order as all parameter vectors.

## Basic use

```julia
include("src/PCSAFT.jl")
using .PCSAFT

m = [1.0]
sigma = [3.7039]
epsilon = [150.03]
mw = [16.0425]
kij = zeros(1, 1)
x = [1.0]

s = evaluate_state(298.15, 1.0e6, x, m, sigma, epsilon, mw, kij, "stable")
p = evaluate_pressure(298.15, s.rho_mol_m3, x, m, sigma, epsilon, kij)

m = [1.0, 2.002]
sigma = [3.7039, 3.6184]
epsilon = [150.03, 208.11]
mw = [16.0425, 44.0956]
kij = zeros(2, 2)

b = bubble_point(300.0, [0.5, 0.5], m, sigma, epsilon, mw, kij)
```

`evaluate_state` returns `rho_mol_m3`, `mass_density_kg_m3`, `Z`,
`Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`, `lnphi`, `phi`, and
`converged`.

`evaluate_pressure` returns `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

`bubble_point` returns `P_Pa`, normalized `y_vapor`, liquid and vapor molar
densities, and `converged`. Failed numerical calculations are reported with
`converged = false` and `NaN` result fields.
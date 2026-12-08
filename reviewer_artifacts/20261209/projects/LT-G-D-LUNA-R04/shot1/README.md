# PCSAFT

This project provides a self-contained Julia implementation of the
non-associating Perturbed-Chain SAFT equation of state of Gross and Sadowski.

Only Julia standard functionality is used. External inputs use SI units:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- molar mass: g/mol
- segment diameter: `sigma_A` in Å
- segment energy: `epsilon_K = epsilon/k` in K

The implementation supports one- and two-component systems with explicit
component parameters. Association and polar contributions are not included.

## Loading

```julia
include("src/PCSAFT.jl")
using .PCSAFT
```

## Homogeneous state

```julia
T = 298.15
P = 1.0e6
x = [0.5, 0.5]
m = [1.0, 2.0]
sigma_A = [3.70, 3.62]
epsilon_K = [150.03, 208.11]
molar_mass_g_mol = [16.0425, 44.0956]
kij = [0.0 0.0; 0.0 0.0]

s = evaluate_state(T, P, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, "stable")
```

The returned named tuple includes `rho_mol_m3`, `Z`, `Ares_J_mol`,
`Hres_J_mol`, `Sres_J_mol_K`, `lnphi`, `phi`, and `converged`.
The `phase` argument may be `"stable"`, `"vapor"`, or `"liquid"`.

## Fixed-density pressure

```julia
p = evaluate_pressure(T, 1000.0, x, m, sigma_A, epsilon_K, kij)
```

This returns `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

## Binary bubble point

```julia
b = bubble_point(T, [0.4, 0.6], m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)
```

The result includes `P_Pa`, normalized `y_vapor`,
`rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`.

Invalid dimensions, nonpositive temperatures or pressures, invalid
compositions, and invalid component parameters raise `ArgumentError`.
Numerical root-finding failures are reported with `converged = false`.

The implementation uses `R = 8.31446261815324 J/(mol K)` and
`N_A = 6.02214076e23 mol^-1`. Segment diameters are internally converted
from Å to number-density units through `1 Å³ = 1e-30 m³`.
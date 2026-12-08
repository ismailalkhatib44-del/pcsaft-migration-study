# PC-SAFT in Julia

This project provides a self-contained Julia implementation of the non-associating perturbed-chain statistical associating fluid theory (PC-SAFT) equation of state.

Only Julia standard-library functionality is used. Component parameters are supplied explicitly:

- `m`: segment number
- `sigma_A`: segment diameter in Å
- `epsilon_K`: segment energy divided by Boltzmann's constant, in K
- `molar_mass_g_mol`: molar mass
- `kij`: symmetric binary-interaction matrix

External units are SI except for `sigma_A`, which is in Å.

## Usage

```julia
using PCSAFT

T = 298.15
P = 1.0e6
x = [1.0]
m = [1.2414]
sigma = [3.2992]
epsilon = [89.223]
mass = [28.0134]
kij = zeros(1, 1)

s = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
println(s.rho_mol_m3, " mol/m³")
println(s.Z)
println(s.lnphi)

p = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, kij)
println(p.P_Pa)
```

For a binary isothermal bubble point:

```julia
T = 110.0
xL = [0.5, 0.5]
m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.030]
mass = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

b = bubble_point(T, xL, m, sigma, epsilon, mass, kij)
```

Returned thermodynamic quantities are residual properties:

- `Ares_J_mol = Ares`
- `Hres_J_mol = Hres`
- `Sres_J_mol_K` uses the constant-volume residual entropy convention
- `Z` is the full compressibility factor
- `lnphi` and `phi` are fugacity coefficients

The implementation follows Gross and Sadowski (2001), including the hard-chain reference contribution, temperature-dependent collision diameter, universal dispersion-series constants, Lorentz-Berthelot combining rules, and binary `kij` corrections.

The universal constants use the listed values from Gross and Sadowski (2001). The gas constant is `R = 8.31446261815324 J/(mol K)` and Avogadro's constant is `6.02214076e23 mol⁻¹`.
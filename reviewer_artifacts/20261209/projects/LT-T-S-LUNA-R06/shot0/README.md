# YourModule

Self-contained Julia implementation of the non-associating perturbed-chain SAFT equation of state.

The implementation supports one- and two-component systems with explicit component parameters:

- `m`: segment number
- `sigma_A`: segment diameter in angstrom
- `epsilon_K`: segment energy divided by Boltzmann's constant, in kelvin
- `molar_mass_g_mol`: molar mass
- `kij`: symmetric binary interaction matrix

External units are SI except for `sigma_A`, which is in angstrom. Temperature is K, pressure is Pa, density is mol/m³ or kg/m³, energy is J/mol, and entropy is J/(mol K).

Example:

```julia
include("src/YourModule.jl")
using .YourModule

T = 298.15
P = 1.0e6
x = [1.0]
m = [1.2414]
sigma = [3.2992]
epsilon = [89.223]
mass = [28.0134]
kij = zeros(1, 1)

s = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
p = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, kij)
```

`Ares_J_mol` is the residual Helmholtz free energy. `Hres_J_mol` and `Sres_J_mol_K` use the residual thermodynamic relations from Gross and Sadowski; entropy is reported in the fixed-volume convention. `phi` and `lnphi` are fugacity coefficients and their logarithms.

The model includes hard-chain and dispersive contributions only. Association and polar terms are outside the scope of this project.
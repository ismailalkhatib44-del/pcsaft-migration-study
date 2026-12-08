# PCSAFT

Self-contained Julia implementation of the non-associating Perturbed-Chain
SAFT equation of state of Gross and Sadowski (2001).

External units are SI: K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K).
Segment diameters are supplied in Å and segment energies as epsilon/k in K.

The constants are:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol⁻¹`

Public interfaces:

```julia
using PCSAFT

evaluate_state(T, P, x, m, sigma_A, epsilon_K,
               molar_mass_g_mol, kij, "stable")

evaluate_pressure(T, rho, x, m, sigma_A, epsilon_K, kij)

bubble_point(T, x_liquid, m, sigma_A, epsilon_K,
             molar_mass_g_mol, kij)
```

The implementation supports one- and two-component non-associating systems,
validates inputs and symmetric interaction matrices, and reports numerical
success through `converged`.
# PCSAFT

Self-contained Julia implementation of the non-associating Perturbed-Chain
SAFT equation of state of Gross and Sadowski (2001).

External units are SI:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- mass density: kg/m³
- energy: J/mol
- entropy: J/(mol K)
- segment diameter: Å
- segment energy: epsilon/k in K

The gas constant is
`R = 8.31446261815324 J/(mol K)`.
The Avogadro constant is
`N_A = 6.02214076e23 mol⁻¹`.

Public functions:

```julia
using PCSAFT

evaluate_state(T, P, x, m, sigma_A, epsilon_K,
               molar_mass_g_mol, kij, "stable")

evaluate_pressure(T, rho, x, m, sigma_A, epsilon_K, kij)

bubble_point(T, x_liquid, m, sigma_A, epsilon_K,
             molar_mass_g_mol, kij)
```

The implementation supports one- and two-component non-associating systems.
Compositions are validated and normalized. `kij` must be symmetric with a zero
diagonal. Density calculations identify vapor, liquid, or stable roots and
report numerical success through `converged`.
# YourModule

Self-contained Julia implementation of the non-associating Perturbed-Chain Statistical Associating Fluid Theory (PC-SAFT) equation of state.

Public functions:

```text
evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
               molar_mass_g_mol, kij, phase)

evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
             molar_mass_g_mol, kij)
```

Inputs use SI units except that `sigma_A` is in angstrom and `epsilon_K` is epsilon/k in kelvin. Returned densities, energies, enthalpies, and entropies use the units specified by the submission contract.

The implementation uses `R = 8.31446261815324 J/(mol K)` and
`N_A = 6.02214076e23 mol^-1`. Association and polar terms are outside scope.

State calculations return both `rho_mol_m3` and `rho_kg_m3`, together with `Z`, residual Helmholtz energy, residual enthalpy, residual entropy, fugacity coefficients, and `converged`.
# PCSAFT

Self-contained Julia implementation of the non-associating Perturbed-Chain
Statistical Associating Fluid Theory equation of state.

Uses the Gross–Sadowski PC-SAFT formulation with SI external units:
K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). Segment diameters are supplied
as `sigma_A` in Å and energies as `epsilon_K = epsilon/k` in K.

Constants:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.022e23 mol⁻¹`

Residual entropy is reported in the fixed-density, fixed-composition convention:
`Sres/R = -ãres - T(∂ãres/∂T)ρ,x`.

Public interfaces:

```julia
evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
               molar_mass_g_mol, kij, phase)

evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
             molar_mass_g_mol, kij)
```

The implementation supports non-associating one- and two-component systems,
symmetric binary interaction matrices, and stable, vapor, or liquid states.
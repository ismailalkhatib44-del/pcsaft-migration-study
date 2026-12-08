# PCSAFT

Self-contained Julia implementation of the non-associating Perturbed-Chain
Statistical Associating Fluid Theory equation of state.

The implementation uses the Gross–Sadowski PC-SAFT formulation with:

- SI external units: K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K)
- `sigma_A` in Å
- `epsilon_K` as epsilon divided by Boltzmann's constant, in K
- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol⁻¹`
- symmetric `kij` matrices
- arbitrary positive segment number, diameter, energy, and molar-mass values

Load the module with:

```julia
include("src/PCSAFT.jl")
using .PCSAFT
```

Required interfaces are:

```julia
evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
               molar_mass_g_mol, kij, phase)

evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
             molar_mass_g_mol, kij)
```

`phase` is `"stable"`, `"vapor"`, or `"liquid"`. Returned values are named
tuples and include the required thermodynamic properties and a `converged`
flag. Association and polar contributions are intentionally outside scope.
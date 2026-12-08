# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation of state.

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). Segment diameters are supplied in Å and segment energies as ε/k in K.

The gas constant is `R = 8.31446261815324 J/(mol K)`. Avogadro's constant is `6.02214076e23 mol⁻¹`, and `1 Å³ = 1e-30 m³`.

```julia
using PCSAFT

state = evaluate_state(
    T, P, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, "stable"
)

pressure = evaluate_pressure(
    T, rho, x, m, sigma_A, epsilon_K, kij
)

bubble = bubble_point(
    T, x_liquid, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij
)
```

Supported phases are `"stable"`, `"vapor"`, and `"liquid"`. State results expose both the contract density names (`rho_mol_m3`, `rho_mass_kg_m3`) and the public-reference names (`molar_density_mol_m3`, `mass_density_kg_m3`).

The implementation supports one- and two-component non-associating systems using only Julia standard-library functionality.
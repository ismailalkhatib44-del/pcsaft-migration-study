# YourModule

Self-contained Julia implementation of the non-associating Gross–Sadowski
perturbed-chain SAFT equation of state for pure fluids and binary mixtures.

The project uses only Julia standard functionality and accepts explicit
component parameters. Association and polar contributions are not included.

## Interfaces

The manifest exposes:

- `evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)`
- `evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`
- `bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)`

`phase` is `"stable"`, `"vapor"`, or `"liquid"`.

State results include `rho_mol_m3`, `rho_mass_kg_m3`, `Z`,
`Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`, `lnphi`, `phi`, and
`converged`. Pressure results include `P_Pa`, `Z`, `Ares_J_mol`, and
`converged`. Bubble results include `P_Pa`, normalized `y_vapor`, both
phase densities, and `converged`.

## Units and conventions

External units are K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K).
` sigma_A` is supplied in angstrom. `epsilon_K` is ε/k in kelvin.
The gas constant is `8.31446261815324 J/(mol K)` and the Avogadro
constant is `6.02214076e23 mol^-1`.

Compositions are normalized internally after validation. `kij` must be
symmetric with a zero diagonal. Segment numbers may be positive real
values, as used by the published parameterization.

Residual entropy is reported at fixed molar volume and temperature,
consistent with the residual Helmholtz-energy derivative convention used
for the supplied reference values.

## Example

    include("src/YourModule.jl")
    using .YourModule

    result = evaluate_state(
        298.15, 1.0e6,
        [1.0],
        [1.0],
        [3.7039],
        [150.03],
        [16.0425],
        [0.0 0.0],
        "stable"
    )

    println(result.Z)
    println(result.rho_mol_m3)

Unsuccessful numerical calculations return `converged = false`. Invalid
input dimensions, signs, or interaction matrices raise `ArgumentError`.
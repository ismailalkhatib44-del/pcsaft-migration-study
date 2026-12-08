# PCSAFT.jl

A self-contained implementation of the non-associating Gross–Sadowski
PC-SAFT equation of state for pure fluids and mixtures. It uses only Julia
Base and accepts explicit component parameters.

The submission manifest selects `src/PCSAFT.jl`, module `PCSAFT`, and these
public functions:

- `evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`
- `evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
  molar_mass_g_mol, kij, phase)`
- `bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
  molar_mass_g_mol, kij)`

Inputs and outputs use K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K).
`sigma_A` is in angstrom and `epsilon_K` is epsilon divided by Boltzmann's
constant, in kelvin. The implementation uses
`R = 8.31446261815324 J/(mol K)` and the exact SI Avogadro constant
`N_A = 6.02214076e23 mol^-1`.

Example:

    include("src/PCSAFT.jl")
    using .PCSAFT

    result = evaluate_state(
        298.15, 1.0e6,
        [1.0],
        [1.0],
        [3.7039],
        [150.03],
        [16.0425],
        reshape([0.0], 1, 1),
        "stable",
    )

    pressure = evaluate_pressure(
        298.15, 411.0,
        [1.0], [1.0], [3.7039], [150.03],
        reshape([0.0], 1, 1),
    )

`phase` may be `"stable"`, `"vapor"`, or `"liquid"`. Stable-root selection
uses the minimum homogeneous molar Gibbs energy among detected density
roots. Bubble calculations are restricted to binary systems and report
`converged=false` when no distinct liquid and vapor solution can be found.

`Ares_J_mol` is residual Helmholtz energy. `Hres_J_mol` follows the
constant-density temperature derivative of residual Helmholtz energy.
`Sres_J_mol_K` is the corresponding residual entropy at the specified
temperature and density, matching the supplied public-reference
convention. Fugacity coefficients use the residual chemical potential and
the `-log(Z)` pressure conversion.

Reasoning-based self-review covered the ideal-gas limit, dimensional
conversion between molecular angstrom density and molar SI density,
symmetry of mixture combining rules, pure-component fugacity identity,
density-root ordering, thermodynamic derivative signs, composition
normalization, and failure reporting. No compound-name dispatch or
reference-result lookup is present.
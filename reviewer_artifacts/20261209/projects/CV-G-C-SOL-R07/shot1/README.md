# PCSAFT

A self-contained Julia implementation of the non-associating
Gross–Sadowski PC-SAFT equation of state for pure fluids and binary
mixtures.

The public API is:

- `evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)`
- `evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`
- `bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)`

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K).
`molar_mass_g_mol` is supplied in g/mol, `sigma_A` in angstrom, and
`epsilon_K` is epsilon divided by Boltzmann's constant in K.

The implementation uses:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol^-1`
- the universal dispersion constants from Table 1 of Gross and
  Sadowski (2001)
- the inverse compressibility expression specified by equation A.11

`Sres_J_mol_K` follows the fixed-volume residual-entropy convention of
the supplied public reference. The corresponding fixed-pressure
residual entropy is `Sres_J_mol_K + R*log(Z)`.

Example:

    include("src/PCSAFT.jl")
    using .PCSAFT

    state = evaluate_state(
        298.15,
        1.0e6,
        [1.0],
        [1.0],
        [3.7039],
        [150.03],
        [16.0425],
        zeros(1, 1),
        "stable",
    )

The implementation validates dimensions, compositions, parameter
positivity, and the symmetry and diagonal of `kij`. Density roots are
located over the physical packing-fraction interval and filtered for
positive mechanical stability.
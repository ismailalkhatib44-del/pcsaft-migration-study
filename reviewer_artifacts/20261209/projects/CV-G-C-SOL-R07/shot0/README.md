# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT equation of state.

The public API and units are:

- `evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)`
- `evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`
- `bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)`

Temperature is in K, pressure in Pa, molar density in mol/m³, energy in
J/mol, entropy in J/(mol K), molar mass in g/mol, and `sigma_A` in Å.
`epsilon_K` means epsilon divided by Boltzmann's constant, in K.

The implementation uses `R = 8.31446261815324 J/(mol K)` and
`N_A = 6.02214076e23 mol^-1`. It has no non-standard dependencies.

Example:

    include("src/PCSAFT.jl")
    using .PCSAFT

    state = evaluate_state(
        298.15, 1.0e6,
        [1.0],
        [1.0],
        [3.7039],
        [150.03],
        [16.0425],
        zeros(1, 1),
        "stable",
    )

The implementation was checked equation-by-equation against Appendix A of
Gross and Sadowski (2001), including the inverse in equation A.11 and the
published universal dispersion coefficients.
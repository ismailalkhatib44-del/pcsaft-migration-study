# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation of state.

Only Julia standard functionality is used. External inputs use SI units except for `sigma_A`, which is supplied in angstroms.

Public functions:

- `evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)`
- `evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`
- `bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)`

`x`, `m`, `sigma_A`, `epsilon_K`, and `molar_mass_g_mol` are vectors in the same component order. `kij` is a symmetric square matrix with zero diagonal. Compositions are normalized internally.

Allowed phases for `evaluate_state` are `"stable"`, `"vapor"`, and `"liquid"`.

Example:

    include("src/PCSAFT.jl")
    using .PCSAFT

    x = [1.0]
    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    molar_mass = [16.0425]
    kij = zeros(1, 1)

    state = evaluate_state(
        298.15, 1.0e6, x, m, sigma, epsilon, molar_mass, kij, "stable"
    )

    pressure = evaluate_pressure(
        298.15, 400.0, x, m, sigma, epsilon, kij
    )

For binary bubble calculations, provide an interior two-component liquid composition, for example `x_liquid = [0.5, 0.5]`.

Returned state quantities use:

- temperature: K
- pressure: Pa
- molar density: mol/m^3
- mass density: kg/m^3
- residual Helmholtz energy and enthalpy: J/mol
- residual entropy: J/(mol K)
- segment diameter: angstrom
- segment energy parameter: K

The implementation uses `R = 8.31446261815324 J/(mol K)` and
`N_A = 6.02214076e23 mol^-1`. Density conversions use
`1 angstrom^3 = 1e-30 m^3`. Unsuccessful numerical calculations return
`converged = false`; invalid inputs raise `ArgumentError`.
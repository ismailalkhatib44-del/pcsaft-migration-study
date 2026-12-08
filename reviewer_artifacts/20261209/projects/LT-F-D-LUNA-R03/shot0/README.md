# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation of state for one- and two-component systems.

Only Julia base functionality is used. Component parameters are supplied explicitly; compound-name databases and lookup tables are not used.

## Interfaces

The submission manifest points to `src/PCSAFT.jl` and exposes:

- `evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`
- `evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)`
- `bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)`

Units are:

- temperature: K
- pressure: Pa
- molar density: mol/m^3
- molar mass: g/mol
- segment diameter: angstrom
- segment energy: epsilon/k in K
- residual energies: J/mol
- residual entropy: J/(mol K)

The gas constant is `R = 8.31446261815324 J/(mol K)`. The implementation uses `N_A = 6.022e23 mol^-1` and `1 m^3 = 1e30 Å^3` internally.

## Example

    using PCSAFT

    m = [1.0]
    sigma = [3.7039]
    epsilon_K = [150.03]
    molar_mass = [16.0425]
    kij = zeros(1, 1)
    x = [1.0]

    result = evaluate_state(
        298.15, 1.0e7, x, m, sigma, epsilon_K,
        molar_mass, kij, "stable"
    )

    println(result.Z)
    println(result.rho_mol_m3)
    println(result.lnphi)

For a binary bubble point, provide a two-element liquid composition and a two-by-two symmetric `kij` matrix. The returned `converged` flag must be checked before using numerical results. Density calculations select the lowest-density root for `"vapor"`, the highest-density root for `"liquid"`, and the lowest residual Gibbs-energy root for `"stable"`.
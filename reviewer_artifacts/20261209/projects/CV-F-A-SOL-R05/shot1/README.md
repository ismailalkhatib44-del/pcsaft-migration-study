# PCSAFT.jl

This project implements the non-associating Gross–Sadowski PC-SAFT equation
of state for one- and two-component systems using only Julia Base.

The submission manifest is `submission.toml`, and the entry file is
`src/PCSAFT.jl`.

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). The explicit
`sigma_A` input is in angstrom. Constants are
`R = 8.31446261815324 J/(mol K)` and
`N_A = 6.02214076e23 mol^-1`.

Example:

    include("src/PCSAFT.jl")
    using .PCSAFT

    T = 298.15
    P = 2.0e6
    x = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    molar_mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    state = evaluate_state(T, P, x, m, sigma, epsilon,
                           molar_mass, kij, "stable")

    fixed_density = evaluate_pressure(
        T, state.rho_mol_m3, x, m, sigma, epsilon, kij)

    bubble = bubble_point(
        110.0, [0.5, 0.5], m, sigma, epsilon,
        molar_mass, kij)

`evaluate_state` returns molar and mass densities, compressibility factor,
residual Helmholtz energy, residual enthalpy, fixed-volume residual entropy,
fugacity coefficients, logarithmic fugacity coefficients, and a convergence
flag.

`evaluate_pressure` evaluates pressure, compressibility factor, and residual
Helmholtz energy at fixed density. `bubble_point` enforces equality of
component fugacities and returns pressure, normalized vapor composition, and
the liquid and vapor molar densities.

Inputs are checked for dimensions, positivity, normalized composition,
symmetric `kij`, and a zero interaction-parameter diagonal. Density roots are
bounded below the physical closest-packing limit. Pressure residuals, finite
fugacity coefficients, normalized bubble compositions, and distinct positive
phase densities are checked before a result is marked converged.
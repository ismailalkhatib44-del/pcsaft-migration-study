# PCSAFTTitan

Self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation of state for one- and two-component systems. It uses Julia Base only and accepts explicit component parameters.

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). `sigma_A` is supplied in ångström. Constants are `R = 8.31446261815324 J/(mol K)` and `N_A = 6.02214076e23 mol⁻¹`.

Usage:

    include("src/PCSAFTTitan.jl")
    using .PCSAFTTitan

    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    x = [0.5, 0.5]
    kij = [0.0 0.03; 0.03 0.0]

    s = evaluate_state(
        298.15, 8.0e6, x, m, sigma, epsilon,
        mass, kij, "stable"
    )

    p = evaluate_pressure(
        298.15, 3500.0, x, m, sigma, epsilon, kij
    )

    b = bubble_point(
        110.0, [0.2, 0.8], m, sigma, epsilon,
        mass, kij
    )

`evaluate_state` returns molar and mass densities, `Z`, residual Helmholtz energy, residual enthalpy, residual entropy at fixed molar density, fugacity coefficients, and `converged`. Phase selection accepts `"stable"`, `"vapor"`, or `"liquid"`.

`evaluate_pressure` evaluates pressure and residual Helmholtz energy at fixed molar density.

`bubble_point` solves binary isothermal fugacity equality and reports pressure, normalized vapor composition, and both phase densities. Unsuccessful phase calculations return `converged=false`.

The implementation uses the Gross–Sadowski universal dispersion constants, Barker–Henderson temperature-dependent diameters, Lorentz–Berthelot combining rules, and the supplied symmetric `kij`. Association and polar contributions are outside scope.
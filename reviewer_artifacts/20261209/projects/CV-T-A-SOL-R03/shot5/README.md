# PCSAFT.jl

A self-contained Julia implementation of non-associating PC-SAFT following Gross and Sadowski (2001). It supports pure and binary homogeneous states, fixed-density pressure calculations, fugacity coefficients, residual caloric properties, and binary isothermal bubble points.

Only Julia standard-library functionality is used.

## Units

- Temperature: K
- Pressure: Pa
- Molar density: mol/m³
- Mass density: kg/m³
- Energy: J/mol
- Entropy: J/(mol K)
- Molar-mass input: g/mol
- `sigma_A`: ångström
- `epsilon_K`: epsilon divided by Boltzmann's constant, K

The implementation uses `R = 8.31446261815324 J/(mol K)` and `N_A = 6.02214076e23 mol⁻¹`. Association and polar terms are outside scope.

## Usage

The interoperability manifest is `submission.toml`; the entry file is `src/PCSAFT.jl`.

    using PCSAFT

    T = 298.15
    P = 2.0e6
    x = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    Mw = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    state = evaluate_state(
        T, P, x, m, sigma, epsilon, Mw, kij, "stable"
    )

    fixed_density = evaluate_pressure(
        T, state.rho_mol_m3, x, m, sigma, epsilon, kij
    )

    bubble = bubble_point(
        110.0, [0.5, 0.5], m, sigma, epsilon, Mw, kij
    )

The phase selector may be `"stable"`, `"vapor"`, or `"liquid"`.

Invalid dimensions, nonpositive state variables, nonsymmetric interaction matrices, and unnormalized compositions raise argument errors. Unsuccessful numerical calculations return `converged = false`.

Bubble calculations use fugacity equality with phase-specific density roots. Pressure bracketing and successive substitution are attempted first, followed by bounded Newton iteration and adaptive composition continuation. Continuation uses small steps, secant prediction, and multiple local restart guesses to retain the physical two-phase branch at lean compositions. A result is accepted only when both fugacity equalities hold, compositions are normalized, and distinct positive liquid and vapor densities exist.
# TitanPCSAFT.jl

A self-contained Julia implementation of the non-associating
Gross–Sadowski PC-SAFT equation of state.

It supports:

- pure fluids and binary mixtures;
- explicit symmetric binary interaction parameters;
- fixed-density pressure calculations;
- stable, vapor, and liquid phase-root selection;
- residual Helmholtz energy, enthalpy, and entropy;
- fugacity coefficients; and
- isothermal binary bubble points.

Only Julia Base is required.

## Units

Inputs and outputs use SI units except `sigma_A`, which is supplied in
angstrom:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- mass density: kg/m³
- energy: J/mol
- entropy: J/(mol K)
- molar mass input: g/mol
- `epsilon_K`: epsilon divided by Boltzmann's constant, in K

The implementation uses:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol⁻¹`

Association and polar contributions are outside scope.

## Interface

The submission manifest maps the required entry points to:

- `evaluate_state`
- `evaluate_pressure`
- `bubble_point`

Example:

    using TitanPCSAFT

    T = 298.15
    P = 2.0e6
    x = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mw = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    state = evaluate_state(
        T, P, x, m, sigma, epsilon, mw, kij, "stable"
    )

    pressure = evaluate_pressure(
        T, state.rho_mol_m3,
        x, m, sigma, epsilon, kij
    )

    bubble = bubble_point(
        110.0, [0.5, 0.5],
        m, sigma, epsilon, mw, kij
    )

Valid phase selectors are `"stable"`, `"vapor"`, and `"liquid"`.
Invalid dimensions, compositions, temperatures, pressures, parameters,
or interaction matrices raise clear argument errors. Numerical
failures are returned with `converged=false`.

The bubble calculation uses a safeguarded binary composition solve in
logit space followed by a logarithmically bracketed pressure solve.
This remains stable for asymmetric mixtures where direct successive
substitution of K-values may diverge.
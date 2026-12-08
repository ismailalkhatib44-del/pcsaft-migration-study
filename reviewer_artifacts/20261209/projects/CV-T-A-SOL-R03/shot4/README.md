# PCSAFT.jl

A self-contained Julia implementation of the non-associating
perturbed-chain SAFT equation of state described by Gross and Sadowski
(2001). It supports pure fluids, binary mixtures, fixed-density pressure
calculations, fugacity coefficients, residual caloric properties, and
binary isothermal bubble points.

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

Constants used are `R = 8.31446261815324 J/(mol K)` and
`N_A = 6.02214076e23 mol⁻¹`. Association and polar terms are outside
scope.

## Usage

The interoperability manifest is `submission.toml`, and the entry file is
`src/PCSAFT.jl`.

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

`phase` may be `"stable"`, `"vapor"`, or `"liquid"`.

Invalid dimensions, nonpositive state variables, nonsymmetric interaction
matrices, and unnormalized compositions raise clear argument errors.
Unsuccessful numerical calculations return `converged = false`.

Bubble points are first solved by pressure bracketing with fugacity-based
successive substitution. A bounded two-variable Newton solver provides a
fallback. If a composition is difficult to initialize directly, a
composition-continuation solver follows the physical bubble branch from an
equimolar state using adaptive steps. Only roots satisfying both component
fugacity equalities and having distinct positive liquid and vapor densities
are accepted.
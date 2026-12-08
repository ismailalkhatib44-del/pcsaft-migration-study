# PCSAFT.jl

A self-contained Julia implementation of the non-associating perturbed-chain
SAFT equation of state described by Gross and Sadowski (2001). It supports
pure fluids, binary mixtures, density/pressure calculations, fugacity
coefficients, residual caloric properties, and binary isothermal bubble
points.

Only Julia standard functionality is used.

## Units and conventions

External units are:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- mass density: kg/m³
- energy: J/mol
- entropy: J/(mol K)
- molar mass input: g/mol
- `sigma_A`: ångström
- `epsilon_K`: epsilon divided by Boltzmann's constant, in K

The implementation uses `R = 8.31446261815324 J/(mol K)` and
`N_A = 6.02214076e23 mol⁻¹`. Association and polar contributions are not
included. `Sres_J_mol_K` is the constant-volume residual entropy convention
obtained from the residual Helmholtz energy.

## Loading

From the project directory:

    julia --project=. -e 'using PCSAFT'

The interoperability manifest is `submission.toml`; its entry file is
`src/PCSAFT.jl`.

## Example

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

`phase` may be `"stable"`, `"vapor"`, or `"liquid"`. Invalid dimensions,
nonpositive state variables, nonsymmetric interaction matrices, and
unnormalized compositions raise clear argument errors. Numerical failures
return `converged = false` instead of presenting a failed state as valid.
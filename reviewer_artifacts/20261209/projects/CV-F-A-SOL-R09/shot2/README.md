# PCSAFT.jl

A self-contained Julia implementation of the non-associating
Gross–Sadowski (2001) perturbed-chain SAFT equation of state for pure
fluids and binary mixtures.

The implementation provides:

- hard-chain and dispersion Helmholtz contributions;
- Lorentz–Berthelot combining rules with symmetric `kij`;
- fixed-density pressure calculations;
- pressure-to-density root selection;
- residual Helmholtz energy, enthalpy, entropy, and fugacity coefficients;
- isothermal binary bubble-point calculations;
- adaptive bubble-bracket refinement near a phase-root validity boundary.

Only Julia Base is used.

## Units

External quantities use SI units except `sigma_A`, which is supplied in
angstrom, and `epsilon_K`, which is epsilon divided by Boltzmann's
constant in kelvin. Molar masses are supplied in g/mol.

Constants:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol^-1`

Residual-property conventions are:

- `Ares_J_mol = R*T*alpha_res`
- `Hres_J_mol = R*T*(-T*d(alpha_res)/dT + Z - 1)`
- `Sres_J_mol_K = R*(-T*d(alpha_res)/dT - alpha_res)`

Association and polar contributions are outside scope.

## Loading

    include("src/PCSAFT.jl")
    using .PCSAFT

## Fixed-density pressure

    x = [1.0]
    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    kij = zeros(1, 1)

    result = evaluate_pressure(
        298.15, 411.0, x, m, sigma, epsilon, kij
    )

## Homogeneous state

    mw = [16.0425]
    state = evaluate_state(
        298.15, 1.0e6, x, m, sigma, epsilon, mw, kij, "stable"
    )

The phase argument is `"stable"`, `"vapor"`, or `"liquid"`.

## Binary bubble point

    m = [1.0, 2.0020]
    sigma = [3.7039, 3.6184]
    epsilon = [150.03, 208.11]
    mw = [16.0425, 44.0956]
    x = [0.5, 0.5]
    kij = [0.0 0.0; 0.0 0.0]

    bubble = bubble_point(
        230.0, x, m, sigma, epsilon, mw, kij
    )

Compositions are normalized internally. Invalid dimensions, temperatures,
pressures, compositions, parameters, and interaction matrices raise an
`ArgumentError`. Numerical failures return `converged=false`.
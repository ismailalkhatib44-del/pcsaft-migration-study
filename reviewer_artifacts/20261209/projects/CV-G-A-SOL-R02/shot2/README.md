# PCSAFT.jl

A self-contained Julia implementation of the non-associating
Gross–Sadowski (2001) perturbed-chain SAFT equation of state.

The implementation supports pure fluids and binary mixtures using explicit
component parameters. It provides fixed-density pressure calculations,
homogeneous states, fugacity coefficients, residual caloric properties, and
binary isothermal bubble points. Only Julia Base is used.

## Units and conventions

External units are:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- molar energy: J/mol
- molar entropy: J/(mol K)
- molar mass input: g/mol
- `sigma_A`: Å

`epsilon_K` is epsilon divided by Boltzmann's constant, in K. The gas
constant is `8.31446261815324 J/(mol K)`, and the exact SI Avogadro
constant `6.02214076e23 mol⁻¹` is used.

`Sres_J_mol_K` is the residual entropy obtained from the residual
Helmholtz-energy temperature derivative at fixed molar density.
Association and polar contributions are outside scope.

## Loading

    include("src/PCSAFT.jl")
    using .PCSAFT

## Homogeneous state

    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    mw = [16.0425]
    kij = zeros(1, 1)

    state = evaluate_state(
        298.15, 1.0e6, [1.0],
        m, sigma, epsilon, mw, kij, "stable"
    )

The result contains `rho_mol_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`,
`Sres_J_mol_K`, `lnphi`, `phi`, and `converged`. Use `"vapor"` or
`"liquid"` to select the lowest- or highest-density root explicitly.

## Fixed-density pressure

    result = evaluate_pressure(
        298.15, 411.0, [1.0],
        m, sigma, epsilon, kij
    )

The result contains `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

## Binary bubble point

    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mw = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    bubble = bubble_point(
        110.0, [0.5, 0.5],
        m, sigma, epsilon, mw, kij
    )

The result contains `P_Pa`, normalized `y_vapor`,
`rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`.

The bubble calculation uses pressure continuation, equality of component
fugacities, safeguarded vapor-composition refinement, and explicit liquid
and vapor density-root selection.

Inputs are dimension-checked, compositions are sum-normalized, and invalid
temperatures, pressures, parameters, compositions, or interaction matrices
raise clear errors. Numerical failures are returned with
`converged=false` and non-finite result fields.
# PCSAFT.jl

This is a self-contained Julia implementation of the non-associating
Gross–Sadowski perturbed-chain SAFT equation of state. It supports pure fluids
and binary mixtures using explicit component parameters. It does not identify
components by name and does not implement association or polar terms.

The package uses only Julia Base functionality.

## Units and constants

External inputs and outputs use:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- mass density: kg/m³
- energy: J/mol
- entropy: J/(mol K)
- molar mass input: g/mol
- `sigma_A`: angstrom

The gas constant is exactly `8.31446261815324 J/(mol K)`. The Avogadro
constant is `6.02214076e23 mol^-1`. Internally, segment number density is
expressed in molecules/Å³ as in the supplied PC-SAFT formulation.

`Sres_J_mol_K` uses the residual-entropy convention relative to an ideal gas at
the same temperature and molar density. This is the convention represented by
the supplied public reference values. The residual entropy relative to an ideal
gas at the same temperature and pressure is obtained by adding `R*log(Z)`.

## Loading

From the project directory:

    julia --project=. -e 'using PCSAFT'

The frozen evaluator discovers the API through `submission.toml`, whose entry
file is `src/PCSAFT.jl` and whose module is `PCSAFT`.

## Fixed-density pressure

    using PCSAFT

    T = 298.15
    rho = 404.64
    x = [1.0]
    m = [1.2414]
    sigma = [3.2992]
    epsilon = [89.223]
    kij = zeros(1, 1)

    result = evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)

The result contains `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

## Homogeneous state

    molar_mass = [28.0134]
    state = evaluate_state(
        298.15, 1.0e6, x, m, sigma, epsilon, molar_mass, kij, "stable"
    )

The phase selector may be `"vapor"`, `"liquid"`, or `"stable"`. Vapor selects
the lowest-density pressure root, liquid selects the highest-density root, and
stable selects the root with the lowest molar Gibbs energy.

The result contains:

- `rho_mol_m3`
- `Z`
- `Ares_J_mol`
- `Hres_J_mol`
- `Sres_J_mol_K`
- `lnphi` and `phi`
- `converged`

It also includes the convenience value `rho_mass_kg_m3`.

## Binary bubble point

    T = 110.0
    x_liquid = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    molar_mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    bubble = bubble_point(
        T, x_liquid, m, sigma, epsilon, molar_mass, kij
    )

The returned fields are `P_Pa`, normalized `y_vapor`,
`rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`.

## Validation and failure behavior

Functions reject invalid dimensions, nonpositive thermodynamic inputs,
unnormalized or negative compositions, nonpositive component parameters, and
nonsymmetric or nonzero-diagonal interaction matrices with clear exceptions.
A physically unavailable density root or an unsuccessful bubble-point solve is
reported with `converged = false`; failed scalar outputs are `NaN`.

The implementation was reason-checked against these identities and limits:

- `P = Z*rho*R*T`
- zero residual properties as density approaches zero
- pure-component reduction of the mixture expressions
- invariance to simultaneous component reordering
- `ln(phi_i) = mu_i^res/(RT) - ln(Z)`
- `x_i*phi_i^L = y_i*phi_i^V` at a converged bubble point
- Helmholtz-derived residual enthalpy and entropy conventions

The submission manifest is `submission.toml`; the loadable entry file is
`src/PCSAFT.jl`.
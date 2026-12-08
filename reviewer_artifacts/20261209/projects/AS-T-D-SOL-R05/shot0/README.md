# PCSAFTTitan

A self-contained Julia implementation of the non-associating
Gross-Sadowski PC-SAFT equation of state for one- and two-component
systems. It uses only Julia Base and contains no compound database or
case-specific lookup behavior.

## Units and constants

Public inputs and outputs use SI units:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- residual energies: J/mol
- residual entropy: J/(mol K)
- molar mass input: g/mol
- `sigma_A`: ångström, the sole non-SI parameter

The implementation uses
`R = 8.31446261815324 J/(mol K)` and the exact SI Avogadro constant
`N_A = 6.02214076e23 mol⁻¹`. The PC-SAFT energy parameter is supplied as
`epsilon_K = epsilon/k_B` in kelvin.

Association and polar contributions are outside the implemented scope.

## Loading

From the project root:

    include("src/PCSAFTTitan.jl")
    using .PCSAFTTitan

The evaluator discovers the same module and entry points through
`submission.toml`.

## Fixed-density pressure

    T = 298.15
    rho = 411.0
    x = [1.0]
    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    kij = zeros(1, 1)

    result = evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)

The result contains `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

## Homogeneous state

    result = evaluate_state(
        298.15,                 # K
        1.0e6,                  # Pa
        [1.0],                  # composition
        [1.0],                  # segment number
        [3.7039],               # angstrom
        [150.03],               # K
        [16.0425],              # g/mol
        zeros(1, 1),
        "stable",
    )

The result contains `rho_mol_m3`, `Z`, `Ares_J_mol`,
`Hres_J_mol`, `Sres_J_mol_K`, `lnphi`, `phi`, and `converged`.
The phase selector may be `"stable"`, `"vapor"`, or `"liquid"`.
When multiple density roots exist, vapor and liquid select the lowest
and highest roots. Stable selection minimizes the residual Gibbs
energy at the specified pressure, temperature, and composition.

## Binary bubble point

    result = bubble_point(
        110.0,
        [0.20, 0.80],
        [1.2414, 1.0],
        [3.2992, 3.7039],
        [89.223, 150.03],
        [28.0134, 16.0425],
        [0.0 0.03; 0.03 0.0],
    )

The result contains `P_Pa`, normalized `y_vapor`,
`rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`.

## Validation and failure behavior

Invalid dimensions, nonpositive thermodynamic inputs, invalid
compositions, and nonsymmetric interaction matrices raise
`ArgumentError`. A well-formed problem for which a physical root or
phase-equilibrium solution cannot be found returns `converged=false`
and `NaN` numerical fields.

The implementation was reason-checked against the supplied
Gross-Sadowski equations and the following identities and limits:

- `P = rho_mol_m3 * R * T * Z`
- residual properties approach zero in the dilute limit
- one-component mixtures reduce to the pure-fluid equations
- component permutation leaves mixture properties unchanged
- fixed-density and pressure-solved states use the same Helmholtz core
- bubble solutions enforce `x_i*phi_i^L = y_i*phi_i^V`
- residual entropy uses the pressure-temperature convention,
  `Sres = (Hres - Ares)/T - R*log(Z)`
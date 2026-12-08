# PCSAFTSubmission

A self-contained Julia implementation of the 2001 Gross–Sadowski
non-associating PC-SAFT equation of state for pure fluids and binary
mixtures.

The implementation uses only Julia Base. Inputs and outputs use SI units
except `sigma_A`, which is supplied in ångström. Constants are
`R = 8.31446261815324 J mol⁻¹ K⁻¹` and
`N_A = 6.02214076e23 mol⁻¹`.

Load the module directly:

    include("src/PCSAFTSubmission.jl")
    using .PCSAFTSubmission

Example methane state:

    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    mw = [16.0425]
    kij = zeros(1, 1)

    state = evaluate_state(
        298.15, 1.0e6, [1.0], m, sigma, epsilon, mw, kij, "stable"
    )

Fixed-density pressure:

    result = evaluate_pressure(
        298.15, 411.0, [1.0], m, sigma, epsilon, kij
    )

Binary bubble point:

    m = [1.0, 2.002]
    sigma = [3.7039, 3.6184]
    epsilon = [150.03, 208.11]
    mw = [16.0425, 44.0956]
    kij = [0.0 0.0; 0.0 0.0]

    bubble = bubble_point(
        230.0, [0.5, 0.5], m, sigma, epsilon, mw, kij
    )

`evaluate_state` returns molar and mass density, `Z`, residual Helmholtz
energy, residual enthalpy, residual entropy, and fugacity coefficients.
`Sres_J_mol_K` is the residual entropy at the state's temperature and
density, obtained from the temperature derivative of the residual
Helmholtz energy. For states with multiple density roots, `"vapor"`
selects the lowest root, `"liquid"` the highest, and `"stable"` the root
with the lowest residual Gibbs contribution.

The implementation follows Appendix A of Gross and Sadowski (2001):
the BMCSL hard-sphere reference, Wertheim hard-chain contribution,
temperature-dependent Barker–Henderson diameter, fitted dispersion
polynomials, Lorentz–Berthelot combining rules, and symmetric binary
interaction parameters. Density roots are bracketed in packing fraction.
Fugacities are evaluated as fixed-volume mole-number derivatives of the
residual Helmholtz energy, and caloric properties use a centered
fixed-density temperature derivative.
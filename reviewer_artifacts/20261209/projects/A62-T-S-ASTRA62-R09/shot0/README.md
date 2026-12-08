# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for pure fluids and binary mixtures. It uses explicit parameters and requires no external packages or parameter database.

## Quick start

From the project directory, start Julia with `julia --project=.` and enter the following commands.

    using TitanPCSAFT

    m = [1.2414, 1.0000]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    masses = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.2, 0.8]

    liquid = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon,
                            masses, kij, "liquid")
    vapor = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon,
                           masses, kij, "vapor")

    pressure = evaluate_pressure(90.0, liquid.rho_mol_m3, x,
                                 m, sigma, epsilon, kij)

    bubble = bubble_point(110.0, x, m, sigma, epsilon, masses, kij)
    println(bubble.P_Pa, " Pa")
    println(bubble.y_vapor)

For a pure methane calculation, use one-element vectors and a 1 × 1 interaction matrix.

    methane = evaluate_state(298.15, 1.0e6, [1.0], [1.0], [3.7039],
                             [150.030], [16.0425], zeros(1, 1), "stable")

## Units and conventions

| Quantity | Unit |
|---|---|
| Temperature | K |
| Pressure | Pa |
| Molar density | mol/m³ |
| Mass density | kg/m³ |
| Input molar mass | g/mol |
| Segment diameter | Å |
| Segment energy divided by Boltzmann's constant | K |
| Residual Helmholtz energy and enthalpy | J/mol |
| Residual entropy | J/(mol K) |
| Segment count, mole fractions, interaction parameters, Z and lnphi | Dimensionless |

The gas constant is 8.31446261815324 J/(mol K). The Avogadro constant is 6.02214076 × 10²³ mol⁻¹, and one angstrom is 10⁻¹⁰ m.

The returned `Z` includes the ideal-gas contribution. `lnphi` contains natural logarithms of component fugacity coefficients in input order.

`Sres_J_mol_K` uses the fixed-temperature, fixed-volume ideal-gas reference represented in the supplied EgiChem results. It satisfies

    Hres = Ares + T*Sres + R*T*(Z - 1)

The additional `Sres_TP_J_mol_K` uses the ideal gas at the same temperature and pressure, adding `R*log(Z)` as in Gross and Sadowski equation A.47.

## Numerical method

The reduced residual Helmholtz energy combines the hard-chain and dispersion contributions in Appendix A of Gross and Sadowski (2001), DOI 10.1021/ie0003887. The universal constants come from Table 1. The supplied Titan implementation by Daniel Cordier and Cordier et al. (2021), arXiv 2107.06348, provide the migration context and cryogenic examples.

The implementation evaluates pressure analytically. Complex-step differentiation of the same Helmholtz function supplies the fixed-density temperature and composition derivatives. Differentiating the complete chain term includes the explicit composition dependence of the contact-function weights.

Density inversion partitions the physical packing range at pressure turning points and solves on increasing-pressure intervals. `"vapor"` selects the lowest-density root and `"liquid"` the highest. When only one mechanically stable root exists, both labels select it. `"stable"` minimizes homogeneous residual Gibbs energy across available roots. This selection does not perform a multicomponent flash.

The bubble solver enforces equality of component fugacities using damped Newton iterations in log pressure and vapor logit coordinates. It checks density separation, mechanical stability, composition stability and fugacity residuals. Pure composition endpoints use a scalar saturation solver.

Invalid inputs raise exceptions. A failed density or equilibrium calculation raises an error. Successful calculations return `converged=true`. Fixed-density evaluations can return negative pressure in a homogeneous unstable region. Association, explicit polar terms and temperature-dependent interaction parameters are outside scope.

## Verification and submission

The interoperability manifest is `submission.toml`. Its entry file is `src/TitanPCSAFT.jl`.

Run the included checks with `julia --project=. test/runtests.jl`.

The suite covers all 20 supplied public reference states, pressure round trips, independent finite-difference derivative checks, component permutation, dilute limits, Titan liquid and vapor roots, bubble fugacity equality, composition endpoints and invalid inputs.

The one-shot review checked the equations, coefficient transcription, density conversions, residual-property conventions, derivative constraints and interface definitions by reasoning. Compilation and numerical tests were unavailable during preparation, so execution remains unverified.
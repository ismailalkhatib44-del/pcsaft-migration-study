# TitanPCSAFT

A self-contained Julia implementation of the non-associating PC-SAFT equation of state. It accepts explicit parameters for one or two components and uses only Julia standard libraries.

The interoperability manifest is `submission.toml`; its entry file is `src/TitanPCSAFT.jl`. Load with `using TitanPCSAFT` under `julia --project=.`. The entry file can also be included directly, followed by `using .TitanPCSAFT`.

Run the example with `julia --project=. examples/nitrogen_methane.jl`. Run the supplied checks with `julia --project=. test/runtests.jl`.

## Usage

Define component-order vectors:

    using TitanPCSAFT
    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

Evaluate a homogeneous state, a fixed-density pressure, or a bubble point:

    s = evaluate_state(110.0, 500000.0, x, m, sigma, epsilon, mass, kij, "liquid")
    p = evaluate_pressure(110.0, s.rho_mol_m3, x, m, sigma, epsilon, kij)
    b = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

Inputs use K, Pa, mol/m³, angstrom for `sigma`, K for `epsilon/k`, and g/mol for the explicitly named molar-mass input. Outputs use SI, including kg/m³ for mass density. Parameters are never selected by component names. `kij` must be finite, symmetric, and zero on the diagonal; it is held constant during differentiation.

Compositions must be finite, nonnegative, and sum to one within 1e-10. Roundoff within that tolerance is normalized on a private copy. Zero mole fractions are supported. Parameters and input arrays are not modified. Positive noninteger segment counts, including values below one, are accepted.

## Thermodynamic conventions

`Z` is the total compressibility factor, including the ideal contribution of one. `lnphi` contains natural logarithms of fugacity coefficients.

`Ares_J_mol` is residual molar Helmholtz energy relative to an ideal gas at the same temperature and density. `Hres_J_mol` is residual molar enthalpy.

**`Sres_J_mol_K` uses the same-temperature, same-density reference.** This is the entropy convention of the supplied public results. The additional `Sres_PT_J_mol_K` uses the same-temperature, same-pressure reference in Gross and Sadowski equation A.48:

    Sres_PT = Sres + R*log(Z)

For reduced residual Helmholtz energy `a = Ares/(R*T)`, the implementation evaluates:

    Z = 1 + rho*(da/drho)
    Hres = R*T*(-T*(da/dT)_rho,x + Z - 1)
    Sres = R*(-T*(da/dT)_rho,x - a)
    Gres = R*T*(a + Z - 1 - log(Z))

Thus `Hres - T*Sres_PT = Gres = R*T*sum(x .* lnphi)`. Molar mass affects only mass-density conversion, using the mole-fraction-weighted mean.

Constants are `R = 8.31446261815324 J/(mol K)`, `N_A = 6.02214076e23 mol^-1`, and one angstrom equals 1e-10 m. Molecular number density in angstrom^-3 is molar density times `N_A*1e-30`; the implied Boltzmann constant is `R/N_A`.

## Numerical behavior

Pressure is evaluated analytically from the hard-chain and dispersion terms. Complex-step differentiation of the same Helmholtz expression supplies temperature and unconstrained composition derivatives. Composition differentiation holds molar density fixed and does not renormalize perturbed fractions.

Density inversion searches the physical packing domain, locates spinodals, and refines roots within mechanically stable intervals. `"vapor"` selects the lowest density and `"liquid"` the highest. `"stable"` selects the homogeneous root with the lowest Gibbs energy at the supplied composition. It does not perform a binary flash or prove stability against composition changes.

The bubble solver simultaneously enforces equal pressure and component chemical potentials using logarithmic densities and a normalized vapor composition. It uses multiple parameter-derived initial guesses, damped Newton steps, and regularized fallback steps. Successful results require positive pressure, mechanically stable phases, distinct densities, and small pressure and chemical-potential residuals. Exactly pure binary endpoints reduce to a pure coexistence calculation.

Nonphysical inputs raise `ArgumentError` or `DomainError`. Failed root or equilibrium calculations raise `ConvergenceError`. A fixed-density pressure evaluation may legitimately produce negative pressure or describe an unstable homogeneous state; its `converged` field means the specified-density equation was evaluated successfully. Successful density and bubble solves return `converged = true`.

Finite scans and local equilibrium iterations cannot guarantee discovery of every possible root for pathological parameters. Critical coalescence, including density separations below 1e-4 relative, is treated as an unsuccessful distinct-phase bubble calculation. Association, explicit polar contributions, solids, ideal-gas heat-capacity correlations, and full multiphase stability analysis are outside scope.

## Scientific basis and migration decisions

The equations and universal coefficients follow Gross and Sadowski, *Industrial & Engineering Chemistry Research* 40 (2001), 1244–1260, DOI 10.1021/ie0003887, especially Table 1 and Appendix A. The supplied Titan Fortran implementation by Daniel Cordier and the supplied Cordier et al. (2021) manuscript provide the migration context.

The hard-sphere contact expression uses the squared denominator in equation A.7. The dispersion compressibility correction is reciprocal, as required by its definition. Differentiating the full chain Helmholtz expression retains the explicit composition term missing from printed equation A.35 and identified in Cordier's source comments.

Temperature derivatives hold density fixed and differentiate reduced Helmholtz energy consistently. This corrects the legacy enthalpy path, which perturbed temperature while solving at fixed pressure. External databases, mutable saved calculation state, interactive output, process termination, and unfinished association code are replaced by explicit inputs, local calculations, and exceptions. The FOUL output library is not used or reproduced.

The recreated nitrogen/methane example uses the supplied Titan parameters. Its interaction coefficient is an example input, not a built-in EOS constant.

## Review and checks

Reasoning-based review covered coefficient transcription, units, the zero-density limit, Helmholtz/pressure consistency, the complete chain composition derivative, temperature-derivative constraints, entropy-reference conversion, molar-mass weighting, density branch selection, and exclusion of identical-phase bubble solutions.

The included tests cover all 20 supplied homogeneous reference states, six fugacity references, nine bubble references, synthetic-parameter derivative identities, extensive-Helmholtz chemical potentials, component permutation, zero-fraction and dilute limits, pressure round trips, and invalid inputs.

No compilation or tests were executed: the delivery envelope prohibited tools and provided no runtime feedback. The test suite is supplied for execution after extraction.
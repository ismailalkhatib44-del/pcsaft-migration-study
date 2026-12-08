# TitanPCSAFT

A self-contained Julia implementation of the non-associating PC-SAFT equation of state for pure fluids and binary mixtures. All component and interaction parameters are supplied by the caller. The package requires Julia 1.6 or later and uses no external dependencies.

## Quick start

Start Julia in the project directory with `julia --project=.` and enter the following.

    using TitanPCSAFT

    m = [1.2414, 1.0000]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mw = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.20, 0.80]

    liquid = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, mw, kij, "liquid")
    vapor = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, mw, kij, "vapor")

    println(liquid.rho_kg_m3)
    println(vapor.lnphi)

    p = evaluate_pressure(90.0, liquid.rho_mol_m3, x, m, sigma, epsilon, kij)
    println(p.P_Pa)

    b = bubble_point(110.0, x, m, sigma, epsilon, mw, kij)
    if b.converged
        println((b.P_Pa, b.y_vapor))
    end

For a pure methane calculation, use one-element vectors and a one-by-one interaction matrix.

    methane = evaluate_state(298.15, 1.0e6, [1.0], [1.0], [3.7039],
                             [150.03], [16.0425], zeros(1, 1), "stable")

## Conventions

- Temperature is in K and pressure in Pa.
- Molar density is in mol/m³ and mass density in kg/m³.
- `m` is the dimensionless segment count and may be nonintegral.
- `sigma_A` is in angstrom and `epsilon_K` is the segment energy divided by Boltzmann's constant, in K.
- Input molar masses are in g/mol. The mass-density conversion uses the mole-fraction-weighted molar mass.
- Compositions are nonnegative and sum to one. A normalization discrepancy up to 1e-9 is accepted and corrected.
- `kij` is a symmetric dimensionless matrix with zero diagonal. It is held constant during temperature differentiation.
- `Z` includes the ideal contribution of one. `lnphi` contains natural logarithms of component fugacity coefficients in input order.
- Residual molar Helmholtz and enthalpy values are in J/mol. Residual entropy is in J/(mol K).

The constants are R = 8.31446261815324 J/(mol K), Avogadro's constant = 6.02214076 × 10²³ mol⁻¹ and 1 Å³ = 10⁻³⁰ m³.

The supplied public entropy values use the same-temperature, same-density ideal reference. With `a = Ares/(RT)` and `aT` its temperature derivative at fixed molar density and composition, the returned properties satisfy

    Ares = R*T*a
    Hres = R*T*(Z - 1 - T*aT)
    Sres = -R*(a + T*aT)

The additional field `Sres_P_J_mol_K` uses the same-pressure ideal reference, obtained by adding `R*log(Z)` to `Sres_J_mol_K` as in Gross and Sadowski equation A.47.

## Numerical methods

The implementation follows Gross and Sadowski (2001), Table 1 and Appendix A, and the active non-associating equations in Daniel Cordier's Titan Fortran implementation.

The hard-sphere contact function uses equation A.7. The compressibility correction uses the reciprocal in A.11. Composition differentiation includes the explicit derivative of the chain-bond sum in A.4. Complex-step derivatives of the reduced Helmholtz energy provide temperature and composition derivatives without subtractive cancellation.

Pressure inversion locates mechanically stable density intervals, then applies bracketed Newton iteration. `"vapor"` selects the lowest stable density root and `"liquid"` the highest. Both return the available root in a single-root region. `"stable"` minimizes residual Gibbs energy among the homogeneous roots at the specified composition. This selection does not perform a general mixture flash.

The bubble solver uses damped Newton iteration in logarithmic density and vapor-composition coordinates. It checks pressure and chemical-potential equality, positive mechanical slopes and separated phase densities. A result with `converged=false` indicates that no acceptable separated solution was found. Near-critical states and strongly nonideal systems can be difficult to resolve.

Invalid arguments and failed homogeneous density inversions raise Julia exceptions. Fixed-density evaluation preserves a finite negative calculated pressure when the specified density lies in a tensile region. The physical packing limit is π/(3√2). Association and polar interactions are excluded.

## Validation and submission

The discovery manifest is `submission.toml`. The entry file is `src/TitanPCSAFT.jl`.

Run the included tests from the project directory with

    julia --project=. test/runtests.jl

The tests cover the 20 supplied public reference states, pressure inversion, thermodynamic derivative identities, component-order invariance, Titan liquid and vapor branches, binary bubble equilibrium and invalid inputs. Public reference data appear only in the tests.

The one-shot review checked the coefficient transcription, unit conversions, residual entropy convention, composition derivatives, pressure-root selection and bubble-equilibrium Jacobian by reasoning. Compilation and numerical test execution were unavailable before submission, so the test results remain unverified.

## Scientific sources

Gross, J. and Sadowski, G. (2001). *Perturbed-Chain SAFT: An Equation of State Based on a Perturbation Theory for Chain Molecules*. Industrial & Engineering Chemistry Research 40, 1244–1260. DOI 10.1021/ie0003887.

Cordier, D. et al. (2021). *Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers*. The accompanying Titan Fortran implementation is archived under DOI 10.5281/zenodo.5085305.
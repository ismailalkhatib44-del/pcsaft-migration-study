# TitanPCSAFT.jl

A self-contained Julia implementation of non-associating PC-SAFT for pure fluids and binary mixtures, based on Daniel Cordier's Titan Fortran implementation and Gross and Sadowski (2001), DOI 10.1021/ie0003887.

The submission manifest is `submission.toml`. The entry file is `src/TitanPCSAFT.jl`. All three interfaces are exported by `TitanPCSAFT`.

## Running the project

Start Julia from the project directory with `julia --project=.` and enter the following example.

    using TitanPCSAFT

    x = [0.20, 0.80]
    m = [1.2414, 1.0000]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.030; 0.030 0.0]

    liquid = evaluate_state(90.0, 150000.0, x, m, sigma,
                            epsilon, mass, kij, "liquid")

    vapor = evaluate_state(90.0, 150000.0, x, m, sigma,
                           epsilon, mass, kij, "vapor")

    fixed = evaluate_pressure(90.0, liquid.rho_mol_m3,
                              x, m, sigma, epsilon, kij)

    bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

    if bubble.converged
        println(bubble.P_Pa)
        println(bubble.y_vapor)
    end

For a pure fluid, use single-element vectors and a one-by-one interaction matrix.

    methane = evaluate_state(298.15, 1.0e6, [1.0], [1.0],
                             [3.7039], [150.030], [16.0425],
                             zeros(1, 1), "stable")

No external packages, databases or compiled libraries are required.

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
| Residual Helmholtz, enthalpy and Gibbs energies | J/mol |
| Residual entropy | J/(mol K) |

The molar gas constant is 8.31446261815324 J/(mol K). The Avogadro constant is 6.02214076 × 10²³ mol⁻¹. One angstrom equals 10⁻¹⁰ m.

All component vectors share the same ordering. Mole fractions must be finite, nonnegative and sum to one within 10⁻¹⁰. The interaction matrix must be symmetric with zero diagonal. Interaction parameters are held constant during differentiation.

`Z` includes the ideal-gas contribution. `lnphi` contains natural logarithms of the component fugacity coefficients. Fugacity in Pa is obtained with `x .* exp.(state.lnphi) .* state.P_Pa`.

`Sres_J_mol_K` uses the equal-temperature, equal-density ideal reference consistent with the supplied public numerical results. It satisfies the identity `Hres - T*Sres = Ares + R*T*(Z-1)`. The additional field `Sres_TP_J_mol_K` includes the `R*log(Z)` correction from Gross and Sadowski equation A.48 for the equal-temperature, equal-pressure reference.

## Numerical methods

The implementation uses the universal dispersion coefficients from Table 1 and the hard-chain and dispersion contributions of Appendix A. Diameter moment ratios remove the removable zero-density singularities from the hard-sphere expressions.

The pressure calculation uses analytic density derivatives. Complex-step differentiation of the reduced Helmholtz energy supplies fixed-density temperature derivatives and constrained binary composition derivatives. Differentiating the full chain term includes the explicit chain-weight derivative identified in the original Fortran comments.

Density inversion locates mechanically stable intervals using pressure derivatives and refines pressure roots by bisection. The vapor and liquid selectors choose the lowest and highest available stable density roots. Both selectors can return the same root in a single-root region. The stable selector minimizes homogeneous residual Gibbs energy among the available roots. It does not perform a two-phase flash.

Binary bubble calculations solve the two logarithmic fugacity equalities using damped Newton iterations in logarithmic vapor density and vapor composition ratio. Liquid pressure equality is enforced by density inversion. Pure endpoints use a separate saturation-pressure bracket.

Fixed-density evaluation can report negative calculated pressure inside a mechanically unstable region. Density inversion restricts packing fractions to the close-packing limit π/(3√2). Invalid inputs and failed homogeneous inversions raise exceptions. Unresolved bubble points return `converged=false` with NaN numerical fields. As with any finite-resolution branch search, nearly coincident critical roots can be difficult to resolve.

## Verification

Run the included tests with `julia --project=. test/runtests.jl`.

The test suite contains all 20 supplied public reference states, pressure round trips, independent finite-difference derivative checks, thermodynamic identities, component permutation checks, Titan liquid and vapor roots, bubble-point fugacity equality and invalid-input checks. Reference values appear only in the tests.

The submission received a reasoning-based review of the equations, unit conversions, derivative conventions, branch selection and interfaces. Compilation and numerical execution were unavailable under the frozen delivery conditions, so the included tests have not been run.

## Scientific scope

The implementation covers explicit non-associating component parameters and fixed binary interaction coefficients. Association, polar corrections, ideal-gas heat-capacity correlations and transport calculations are outside its scope.

The Titan mixture example follows the supplied parameter fixtures and Cordier et al. (2021), *Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers*, arXiv 2107.06348. The original Titan implementation is archived under DOI 10.5281/zenodo.5085305.
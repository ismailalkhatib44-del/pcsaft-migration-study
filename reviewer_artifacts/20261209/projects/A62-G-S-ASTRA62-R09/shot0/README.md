# GrossPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for pure fluids and binary mixtures. It uses explicit molecular parameters and requires no external packages at runtime.

The submission manifest is `submission.toml`. Its entry file is `src/GrossPCSAFT.jl`, which defines module `GrossPCSAFT`.

## Usage

Start Julia in the project directory with `julia --project=.` and enter

    using GrossPCSAFT

    x = [0.5, 0.5]
    m = [1.2414, 1.0000]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.030; 0.030 0.0]

    s = evaluate_state(298.15, 8.0e6, x, m, sigma, epsilon,
                       mass, kij, "stable")
    println(s.rho_mol_m3, " ", s.Z, " ", s.lnphi)

    p = evaluate_pressure(298.15, s.rho_mol_m3, x, m,
                          sigma, epsilon, kij)
    println(p.P_Pa)

A propane and n-hexane bubble calculation uses

    b = bubble_point(300.0, [0.5, 0.5],
                     [2.0020, 3.0576], [3.6184, 3.7983],
                     [208.110, 236.770], [44.0956, 86.1754],
                     zeros(2,2))
    println(b.P_Pa, " ", b.y_vapor)

For a pure fluid, supply one-element vectors and `zeros(1,1)` for the interaction matrix.

## Inputs and outputs

All interfaces use K, Pa and mol/m³. Segment diameter is in angstrom, segment energy divided by Boltzmann's constant is in K, and the mass input is in g/mol. Mass density is returned in kg/m³. Energies are molar in J/mol and entropies are in J/(mol K).

Mole fractions must be nonnegative and sum to one within 1e-8. The implementation removes roundoff-scale normalization deviations. The interaction matrix must be symmetric with zero diagonal.

`evaluate_state` selects the lowest or highest mechanically stable density for `"vapor"` or `"liquid"`. If only one such root exists, both choices return it. `"stable"` minimizes homogeneous Gibbs energy among the roots at the supplied composition. This selection does not perform a mixture flash.

`lnphi` contains natural logarithms of fugacity coefficients in the original component order. The compressibility output `Z` includes the ideal contribution.

`Ares_J_mol` is the residual Helmholtz energy at equal temperature and density. `Hres_J_mol` includes the residual pressure-volume contribution.

The supplied public entropy values satisfy

    Sres = (Hres - Ares - (Z - 1) * R * T) / T

Accordingly, `Sres_J_mol_K` uses the equal-density reference. The additional `Sres_TP_J_mol_K` field applies the equal-pressure correction `R * log(Z)` from Appendix A.47–A.48. `Gres_J_mol` uses this equal-pressure entropy and satisfies the fugacity-weighted Gibbs identity.

`evaluate_pressure` supports the exact zero-density limit and returns the mathematical EOS pressure even in mechanically unstable regions. Packing fractions above close packing are rejected.

`bubble_point` requires two components, including when one liquid mole fraction is zero. It solves pressure and chemical-potential equality for distinct liquid and vapor densities and a normalized vapor composition.

Successful calls return named tuples with `converged=true`. Invalid inputs and unsuccessful density or coexistence searches raise descriptive exceptions. Near-critical bubble points with numerically indistinguishable phases may fail the separation check.

## Scientific implementation

The model follows Gross and Sadowski, Industrial &amp; Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887, and the supplied Gross `PC_SAFT_PROP.f` routines.

The implementation retains the source precision of the universal dispersion coefficients, including the second-order row multipliers. It uses the reciprocal compressibility correction identified in the source's note about equation A.11.

The constants are `R = 8.31446261815324 J/(mol K)` and `N_A = 6.02214076e23 mol⁻¹`. One cubic angstrom equals `1e-30 m³`. The pressure and density conversions use these constants consistently.

`src/helmholtz.jl` implements the hard-sphere, chain and dispersion energies. Second-order directional differentiation supplies density, temperature and composition derivatives from one Helmholtz expression. The binary composition derivative follows the normalized direction `(1,-1)` and includes differentiation of the explicit chain weights.

`src/density.jl` identifies increasing pressure branches by locating spinodals, then applies bracketed Newton iteration. `src/bubble.jl` uses damped coupled Newton iteration in logarithmic density and composition coordinates, followed by independent branch and local stability checks.

## Verification

Run the included checks from the project directory with

    julia --project=. test/runtests.jl

The test suite contains all 20 supplied public homogeneous reference rows, pressure round trips, independent finite-difference derivative checks, component permutation checks, phase-root selection, the ideal-gas limit, binary bubble fugacity closure and invalid-input checks. Reference values are confined to the test suite.

The submission received a reasoning-based review of coefficient transcription, density conversion, Helmholtz derivatives, entropy conventions, fugacity projection and the coexistence Jacobian. Compilation and numerical tests were not executed in the frozen tool-free environment.
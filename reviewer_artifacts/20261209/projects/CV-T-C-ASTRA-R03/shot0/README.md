# TitanPCSAFT

Self-contained Julia implementation of non-associating PC-SAFT with explicit component parameters. No external packages, databases, executables, or network access are required.

The interoperability manifest is `submission.toml`; the entry file is `src/TitanPCSAFT.jl`. Julia 1.9 or newer is supported.

Run the example with `julia --project=. examples/titan.jl`. Run the supplied tests with `julia --project=. test/runtests.jl`.

## Usage

Load the package with `using TitanPCSAFT`, or load the manifest entry using `include("src/TitanPCSAFT.jl"); using .TitanPCSAFT`.

For methane, define:

    m = [1.0]
    sigma = [3.7039]
    energy = [150.030]
    mass = [16.0425]
    x = [1.0]
    kij = zeros(1, 1)

Evaluate a state:

    s = evaluate_state(298.15, 1e6, x, m, sigma, energy, mass, kij, "stable")

Evaluate pressure at fixed molar density:

    p = evaluate_pressure(298.15, s.rho_mol_m3, x, m, sigma, energy, kij)

For a binary liquid composition, call:

    b = bubble_point(T, x_liquid, m, sigma, energy, mass, kij)

Every calculation returns a named tuple containing `converged`. Check this field before using numerical results. Invalid inputs raise descriptive exceptions. Failed state or equilibrium searches return `converged=false` and a message.

## Units and references

Temperature is K, pressure Pa, molar density mol/m³, mass density kg/m³, molar energy J/mol, and molar entropy J/(mol K). As specified by the interface, segment diameters are supplied in angstrom and molar masses in g/mol; energies are epsilon/k in K.

Constants are `R = 8.31446261815324 J/(mol K)` and `NA = 6.02214076e23 mol⁻¹`. Molecular number density in angstrom⁻³ is molar density multiplied by `NA * 1e-30`.

`Z` is the full compressibility factor, including the ideal contribution of one. `lnphi` contains natural logarithms of fugacity coefficients, not activity coefficients.

The supplied public entropy values use an ideal gas at the same temperature and density. Accordingly, the required `Sres_J_mol_K` is:

    Sres(T,rho) = -R * (a + T * da/dT)

where `a = Ares/(RT)` and differentiation holds molar density and composition fixed. The additional `Sres_TP_J_mol_K` uses the same temperature and pressure reference:

    Sres(T,P) = Sres(T,rho) + R * log(Z)

The other departures are:

    Ares = R*T*a
    Hres = R*T*(-T*da/dT + Z - 1)
    Gres(T,P) = R*T*(a + Z - 1 - log(Z))

Thus `Gres = Hres - T*Sres_TP`, and `Gres/(RT) = sum(x .* lnphi)`. These distinct entropy references explain why the supplied public entropy column cannot be substituted directly into the same-pressure Gibbs identity.

## Scientific implementation

The Helmholtz and pressure equations follow Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887, particularly Table 1 and Appendix A. The supplied Titan Fortran implementation by Daniel Cordier and Cordier et al. (2021), “Vertical compositional variations of liquid hydrocarbons in Titan’s alkanofers,” provide the migration context and example parameters.

The implementation uses the squared denominator in A.7, the reciprocal definition of C1, and the negative sign in C2. Composition derivatives are taken directly from the Helmholtz expression, retaining the chain derivative term omitted in the printed A.35. Unconstrained composition derivatives hold total molar density fixed; the A.33 projection then produces chemical potentials.

Pressure uses explicit analytic density derivatives. Temperature and composition derivatives use complex-step differentiation of the same analytic Helmholtz function. Temperature derivatives hold density fixed and use dimensionless Helmholtz energy, correcting the legacy optional enthalpy calculation. The supplied `kij` matrix is constant during differentiation.

State searches locate pressure extrema and bracket roots on the resulting branches. Mechanically unstable roots are excluded. `"vapor"` chooses the smallest density, `"liquid"` the largest, and `"stable"` the lowest homogeneous molar Gibbs energy. When only one stable root exists, both explicit phase selectors return it. `"stable"` is homogeneous root selection, not a global mixture flash or composition-stability calculation.

Bubble calculations solve equality of both component fugacities using log pressure and vapor log odds. They include multiple starting estimates, safeguarded steps, pressure closure checks, and rejection of collapsed liquid/vapor roots. Endpoint compositions use pure-fluid saturation. Failure to converge is reported rather than replaced by a single-phase answer.

The root search is bounded by packing fraction 0.74048. Extremely close critical roots may be unresolved by the finite extrema search; arbitrary parameter sets need not admit a bubble point. Association, polar contributions, solid properties, ideal-gas heat-capacity correlations, and transport models are outside this project's scope.

Inputs are copied. There is no mutable calculation cache or compound-name-dependent behavior. Compositions must sum to one within 1e-10; only that rounding discrepancy is normalized. Trace and zero component fractions are supported.

## Self-review and verification status

Reasoning-based review checked coefficient transcription, dimensional conversions, dilute limits, chain composition derivatives, density/temperature derivative constraints, both entropy conventions, phase selection, and equilibrium residual definitions.

The included tests cover selected supplied public rows, pressure round trips, independent finite-difference thermodynamic identities, component permutation, ideal-gas limits, binary bubble fugacity equality, and invalid inputs. No compilation or tests were executed during the frozen tool-free attempt; these checks remain executable verification for the runner.
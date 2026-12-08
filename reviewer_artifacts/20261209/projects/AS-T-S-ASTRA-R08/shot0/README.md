# TitanPCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for pure fluids and binary mixtures. Component names and databases are unnecessary. Only Julia Base is needed for calculations; the supplied tests use the Test standard library.

The interoperability manifest is `submission.toml`; its entry file is `src/TitanPCSAFT.jl`, defining module `TitanPCSAFT`.

From the project directory, start `julia --project=.` and enter:

    using TitanPCSAFT
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.2, 0.8]

    liquid = evaluate_state(90.0, 150000.0, x, m, sigma,
                            epsilon, mass, kij, "liquid")
    vapor = evaluate_state(90.0, 150000.0, x, m, sigma,
                           epsilon, mass, kij, "vapor")
    direct = evaluate_pressure(90.0, liquid.rho_mol_m3, x,
                               m, sigma, epsilon, kij)
    bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

For a pure fluid, pass length-one vectors and `zeros(1,1)` for `kij`. Calculations can also be loaded directly with `include("src/TitanPCSAFT.jl")` followed by `using .TitanPCSAFT`.

## Units and reference states

Inputs use K, Pa, dimensionless mole fractions and segment counts, segment diameter in angstrom, epsilon/k in K, and molar mass in g/mol. Output density is mol/m3; the additional mass density is kg/m3. Energies are J/mol and entropies are J/(mol K).

Constants are R = 8.31446261815324 J/(mol K), N_A = 6.02214076e23 mol^-1, and one angstrom = 1e-10 m. The implied Boltzmann constant is R/N_A. The input `kij` is held constant during temperature differentiation.

`Z` includes the ideal contribution, so its dilute limit is one. `lnphi` contains natural logarithms of fugacity coefficients.

`Ares_J_mol` compares the actual fluid with an ideal gas at the same temperature and molar density. `Hres_J_mol` is the conventional residual enthalpy. The required `Sres_J_mol_K` follows the supplied public table's fixed-density reference:

    Ares = R*T*a
    Hres = R*T*(-T*a_T + Z - 1)
    Sres = -R*(a + T*a_T)

Here `a_T` is the derivative at fixed molar density and composition. The public entropy values match this convention: for example PUB-06 gives approximately `(Hres-Ares)/T - R*(Z-1) = -9.53 J/(mol K)`.

For the equal-temperature, equal-pressure ideal-gas reference used in Gross and Sadowski Eq. A.48, use the separately returned `Sres_PT_J_mol_K = Sres_J_mol_K + R*log(Z)`. Accordingly, `Gres_J_mol = Hres_J_mol - T*Sres_PT_J_mol_K`.

## Numerical behavior

The Helmholtz and pressure equations implement Gross and Sadowski (2001), Table 1 and Appendix A. Temperature and independent composition derivatives use complex-step differentiation of the analytic Helmholtz expression. No finite temperature difference, external differentiation package, or thermodynamic lookup table is used.

The implementation retains the inverse in C1, the negative sign in its density derivative, the squared denominator in the hard-sphere contact function, and the explicit chain-composition derivative noted in Cordier's source. Residual enthalpy differentiates reduced Helmholtz energy at fixed density, correcting the legacy PT differentiation path.

Density calculations isolate spinodals on a combined logarithmic and linear packing-fraction grid, then use bracketed solves on mechanically stable intervals. `"vapor"` selects the lowest-density available root; `"liquid"` selects the highest-density root. Both select the same root when only one exists. `"stable"` selects the root with minimum homogeneous Gibbs energy at the supplied composition; it does not assess stability against splitting into phases of different composition.

The binary bubble calculation solves component fugacity equality and vapor normalization using nested composition and pressure iterations. It rejects coincident liquid/vapor densities. Pure-composition endpoints are supported. Failure returns `converged=false`, NaN outputs, and an explanation.

Invalid inputs raise clear exceptions. Mole fractions must be nonnegative and sum to one within 1e-10; accepted roundoff is normalized. The interaction matrix must be finite, symmetric, and have a zero diagonal within 1e-12. State inversion requires positive pressure and temperature. Fixed-density evaluation permits zero density and returns the exact dilute limit.

Packing fractions above 0.74048 are rejected. Fixed-density pressure evaluation does not imply phase stability and may return negative EOS pressures. Very narrow near-critical branches may escape the finite spinodal scan; bubble convergence is not guaranteed near criticality or outside a two-phase region. Association, explicit polar interactions, solid properties, and ideal-gas heat-capacity correlations are outside this project's scope.

## Validation and provenance

Run the supplied checks with:

    julia --project=. test/runtests.jl

The tests cover all 20 supplied public reference states, pressure inversion, the dilute limit, Helmholtz/pressure and caloric identities, component permutation, input rejection, and binary fugacity equality.

This submission was reviewed by reasoning only: no compiler, tests, browser, or other tools were run. The review checked coefficient transcription, molar/number-density conversion, composition differentiation at fixed density, caloric reference conventions, root bracketing, and rejection of trivial bubble solutions. Test files are supplied for subsequent execution; passing results are not claimed.

Scientific basis: Gross and Sadowski, *Industrial & Engineering Chemistry Research* 40 (2001), 1244–1260, DOI 10.1021/ie0003887. Migration source: Daniel Cordier's supplied PC-SAFT-Titan Fortran implementation and Cordier et al. (2021), “Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers.” Console-formatting utilities and unfinished association routines are not included.
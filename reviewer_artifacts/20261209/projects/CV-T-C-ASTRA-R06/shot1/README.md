# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for one or two components, based on the supplied Daniel Cordier Titan implementation and Gross and Sadowski (2001), Table 1 and Appendix A. All component parameters are explicit. Runtime calculations use Julia Base only; the tests use the Test standard library.

Run the supplied example from the project directory:

    julia --project=. examples/titan.jl

Run the supplied tests:

    julia --project=. -e 'using Pkg; Pkg.test()'

To use the package:

    using TitanPCSAFT
    m = [1.2414, 1.0000]
    sigma = [3.2992, 3.7039]
    epsilon = [89.2230, 150.0300]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.2, 0.8]
    s = evaluate_state(110.0, 2e5, x, m, sigma, epsilon, mass, kij, "liquid")
    p = evaluate_pressure(110.0, s.rho_mol_m3, x, m, sigma, epsilon, kij)
    b = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

Always inspect `converged`. The evaluator can also load the module directly by including the entry file identified in `submission.toml`.

Inputs use kelvin, pascal, and mol/m3. Segment diameter is in angstrom, epsilon/k is in kelvin, and the explicitly named molar-mass input is in g/mol. Energies are in J/mol, entropy in J/(mol K), and the additional mass-density output in kg/m3. Constants are R = 8.31446261815324 J/(mol K), NA = 6.02214076e23 mol^-1, and one angstrom = 1e-10 m. These imply kB = R/NA.

`Z` includes the ideal-gas contribution. `Ares_J_mol` and `Sres_J_mol_K` are departures from the ideal gas at the same temperature, density, and composition. This entropy convention matches the supplied public reference values. `Hres_J_mol` uses the ideal gas at the same temperature and pressure. The additional `Sres_TP_J_mol_K` explicitly supplies entropy departure at the same temperature and pressure. `lnphi` contains natural logarithms of fugacity coefficients. The binary interaction matrix is held constant during temperature differentiation.

With `a = Ares/(R*T)` and `aT` its temperature derivative at fixed density and composition, the identities used are:

    Hres/(R*T) = -T*aT + Z - 1
    Sres/R = -T*aT - a
    Sres_TP = Sres + R*log(Z)
    Gres/(R*T) = a + Z - 1 - log(Z)
    Hres - T*Sres_TP = Gres
    sum(x .* lnphi) = Gres/(R*T)

Gross and Sadowski A.47 distinguishes the two entropy reference states; A.48 gives the pressure-based departure. The repair changes the required entropy field to the density-based departure, retaining the pressure-based result under its explicit name. The EOS, derivatives, enthalpy, fugacities, and phase solvers are unchanged.

Composition derivatives are unconstrained derivatives at fixed total molecular density. Public compositions must be nonnegative and sum to one within 1e-10; only that small rounding discrepancy is normalized. Zero component fractions are supported.

Density inversion locates stationary points of the isotherm and solves pressure on its increasing branches. `"vapor"` selects the lowest-density mechanically stable root and `"liquid"` the highest. `"stable"` selects the homogeneous root with minimum Gibbs energy at the supplied composition. This is a homogeneous-root choice, not a mixture flash or a global composition-stability calculation. Both phase selectors return the same root when only one exists.

The binary bubble solver enforces both component fugacity equalities using log pressure and a vapor-composition logit, with damping and multiple parameter-derived initial guesses. Exact pure endpoints use pure saturation. Unresolved cases return `converged=false`; absent phase coexistence and very near-critical states can produce this outcome. Numerically indistinguishable phases are rejected. Packing fractions above the close-packed-sphere bound are outside the supported domain.

Association, polar contributions, solid heat capacities, and fitted ideal-gas heat-capacity correlations are outside this project's scope. No component database, external service, executable, or reference-result lookup is used.

Scientific attribution: Daniel Cordier's supplied PC-SAFT-Titan Fortran implementation; Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887; Cordier et al., “Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers” (2021). The example uses the supplied Titan N2/CH4 parameters.

Final submission note: the manifest is `submission.toml`, and the entry file is `src/TitanPCSAFT.jl`. The entropy repair was reviewed algebraically against A.47–A.50 and the disclosed failures. Supplied tests include entropy reference comparisons, its independent Helmholtz derivative, and both reference-state identities. No tools, compilation, or tests were run during this repair.
PCSAFT implements the non-associating Gross–Sadowski (2001) equation of state for one or two explicitly parameterized components. It uses only Julia standard libraries. Association, polar corrections, and compound-name databases are not included.

The discovery manifest is `submission.toml`; the entry file is `src/PCSAFT.jl`; the module is `PCSAFT`. Julia 1.8 or later is supported.

From this project directory, start Julia with `julia --project=.` and enter:

    using PCSAFT
    m = [1.0000, 2.0020]
    sigma = [3.7039, 3.6184]
    epsilon = [150.030, 208.110]
    mass = [16.0425, 44.0956]
    kij = [0.0 0.0; 0.0 0.0]
    x = [0.4, 0.6]
    s = evaluate_state(320.0, 5e6, x, m, sigma, epsilon, mass, kij, "stable")
    p = evaluate_pressure(320.0, s.rho_mol_m3, x, m, sigma, epsilon, kij)
    b = bubble_point(200.0, x, m, sigma, epsilon, mass, kij)

Alternatively, `include("src/PCSAFT.jl"); using .PCSAFT` loads the entry file directly. No package installation or external data is required.

Inputs and outputs follow the frozen contract. Temperature is in K, pressure in Pa, and molar density in mol/m3. `sigma_A` is in angstrom, `epsilon_K` is epsilon/k in K, and input molar masses are in g/mol. Energies are J/mol, entropies are J/(mol K), and the optional `rho_mass_kg_m3` output is in kg/m3. All component vectors share an order. Composition must be nonnegative and sum to one within 1e-8; accepted rounding error is normalized. Parameters m, sigma, epsilon, and molar mass must be positive. Fractional m below one is supported. The symmetric, finite kij matrix must have a zero diagonal.

The implementation uses R = 8.31446261815324 J/(mol K), exact Avogadro constant N_A = 6.02214076e23 mol^-1, and 1 angstrom^3 = 1e-30 m^3. The corresponding Boltzmann constant is R/N_A = 1.380649e-23 J/K. The original paper's rounded Avogadro constant is not used.

`Z` is the total compressibility factor, including the ideal contribution of one. This differs from the supplied reference display labeled “Compressibility factor,” which reports Z minus one.

The entropy convention deserves explicit attention. The supplied public entropy values follow the fixed-temperature, fixed-density residual definition. Therefore the required `Sres_J_mol_K` field is

    Sres(T,rho) = -R * (a + T * da/dT)
    a = Ares/(R*T), with the derivative at fixed rho and composition.

For example, the public values satisfy `Sres = (Hres - Ares)/T - R*(Z-1)`. The paper's pressure-referenced residual entropy is also returned, under `Sres_TP_J_mol_K = Sres_J_mol_K + R*log(Z)`. `Gres_J_mol` uses that pressure-referenced convention. Thus `Gres = Hres - T*Sres_TP = R*T*sum(x .* lnphi)`. No ideal-gas heat-capacity model is needed for these residual properties.

Helmholtz energy follows Appendix A.3–A.19 and Table 1 of Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887. Mixing uses arithmetic segment diameters and geometric energies multiplied by `(1-kij)`. Pressure uses the analytic density derivative. An internal scalar forward-derivative type evaluates temperature and unconstrained composition derivatives of the complete Helmholtz expression. Chemical potentials use the mole-fraction projection in A.33. This includes the derivative of the explicit chain weight in A.4, which is missing from the printed A.35. The hard-sphere contact expression follows A.7, and dispersion derivatives are taken from A.10 rather than the mislabeled left side of A.38.

A density-independent moment-ratio reformulation of A.6 and `log1p` preserve the dilute limit. Fixed-density calculations accept zero density and return P = 0, Z = 1, and Ares = 0. Packing fractions at or above pi/(3*sqrt(2)) are rejected. Negative calculated pressures can occur on homogeneous isotherms; `mechanically_stable` distinguishes the sign of the isothermal pressure derivative.

Density inversion locates spinodals using a combined logarithmic and linear packing-fraction grid, refines slope extrema, and brackets roots on increasing pressure branches. `"vapor"` chooses the lowest density and `"liquid"` the highest; when only one root exists, both select that root. `"stable"` selects minimum Gibbs energy among homogeneous density roots at the specified composition. This is not a global mixture flash or a test against composition splitting.

The binary bubble solver solves pressure equality and both component chemical-potential equalities using logarithmic densities and vapor composition odds. Damped Newton steps, regularized fallback steps, and deterministic parameter-based starting points are used. The nonlinear Jacobian uses central finite differences; thermodynamic properties and chemical potentials themselves use analytic expressions and forward differentiation. Accepted results require distinct densities, positive pressures, mechanical stability, fugacity closure, and the outer liquid/vapor density branches. Zero liquid mole fractions reduce to pure-component saturation.

Every successful calculation returns `converged=true`. Invalid inputs raise descriptive errors. Unresolved state or bubble calculations return `converged=false`, NaN result fields, and a message. Near criticality, extreme parameter scales, very low vapor pressures, or additional liquid-liquid equilibria can defeat the bounded search; failure is reported rather than replaced with an ideal or trivial equal-phase result. Global multiphase stability and solid equilibria are outside scope.

Run the supplied checks with:

    julia --project=. test/runtests.jl

The tests contain all 20 supplied homogeneous reference rows, pressure closure, independent finite-difference thermodynamic identities, chemical-potential amount derivatives, component permutation and pure-endpoint checks, dilute limits, invalid inputs, and binary/pure-endpoint equilibrium closure. Rounded public data are compared with explicit tolerances; reference data are never used by the implementation.

Delivery self-review covered coefficient transcription, SI conversion, dispersion prefactors, density and temperature differentiation, the explicit chain composition derivative, entropy reference conventions, branch selection, and rejection of trivial bubble solutions. No compiler or tests were run in this tool-free attempt; the included tests are executable checks for the runner, not a claim of observed passing results.
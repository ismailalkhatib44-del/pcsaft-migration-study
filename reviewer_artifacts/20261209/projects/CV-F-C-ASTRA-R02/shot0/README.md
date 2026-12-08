# PCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one or two components, based on Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, Table 1 and Appendix A. Only Julia standard libraries are used. Parameters are supplied explicitly; compound names and reference cases do not affect the calculations.

## Loading and usage

From the project directory, start `julia --project=.` and enter:

    using PCSAFT

    m = [1.0, 2.0020]
    sigma = [3.7039, 3.6184]
    epsilon = [150.03, 208.11]
    mass = [16.0425, 44.0956]
    kij = zeros(2, 2)
    x = [0.5, 0.5]

    state = evaluate_state(423.15, 2.0e6, x, m, sigma, epsilon,
                           mass, kij, "stable")
    pressure = evaluate_pressure(423.15, state.rho_mol_m3,
                                 x, m, sigma, epsilon, kij)

For a propane/hexane bubble point:

    bubble = bubble_point(298.15, [0.5, 0.5],
                          [2.0020, 3.0576], [3.6184, 3.7983],
                          [208.11, 236.77], [44.0956, 86.1754],
                          zeros(2, 2))

Check `converged` before using results. The module can also be loaded directly with `include("src/PCSAFT.jl"); using .PCSAFT`.

## Units and conventions

Inputs use K, Pa, mol/m³, and molar masses in g/mol. Segment diameter `sigma_A` is in angstrom; `epsilon_K` is epsilon divided by Boltzmann's constant, in K. Segment number `m` is positive and need not be an integer or exceed one. Zero dispersion energy is supported as a limiting case.

Outputs use mol/m³, kg/m³, J/mol, and J/(mol K). `Z` is the full compressibility factor, including the ideal contribution of one. `lnphi` contains natural logarithms of fugacity coefficients.

Constants are:

- R = 8.31446261815324 J/(mol K).
- Avogadro constant = 6.02214076 × 10²³ mol⁻¹.
- One angstrom = 10⁻¹⁰ m.
- The implied Boltzmann constant is R/NA = 1.380649 × 10⁻²³ J/K.

Writing `a = Ares/(RT)` and taking temperature derivatives at fixed molar density and composition, the returned properties are:

- `Ares_J_mol = R*T*a`.
- `Hres_J_mol = R*T*(Z - 1 - T*a_T)`.
- `Sres_J_mol_K = -R*(a + T*a_T)`.
- `Sres_TP_J_mol_K = Sres_J_mol_K + R*log(Z)`.
- `Gres_J_mol = R*T*(a + Z - 1 - log(Z))`.

**Entropy reference:** the required `Sres_J_mol_K` matches the supplied public results, which use the ideal gas at the same temperature and density. The paper's pressure-referenced residual entropy, Appendix A.48, is returned separately as `Sres_TP_J_mol_K`. These references differ by R log(Z). This distinction also explains why `Hres - T*Sres_J_mol_K` is not the pressure-referenced residual Gibbs energy.

Mole fractions must be nonnegative and sum to one within 1e-8; accepted roundoff is normalized. All parameter vectors must have matching dimensions. The interaction matrix must be finite, symmetric, and have a zero diagonal within 1e-12. Temperature and input pressure must be positive. Fixed-density pressure evaluation accepts zero density and reports the exact ideal dilute limit.

## Numerical method

The implementation evaluates a single residual Helmholtz expression, comprising the hard-chain and dispersion contributions. A local second-order forward differentiation algebra supplies temperature, density, and composition derivatives. No finite differences are used by the implementation.

The hard-sphere expression is rearranged using density-independent moment ratios, avoiding its apparent zero-density singularity. Contact values use `log1p` to retain dilute-limit precision. Composition derivatives include the derivative of the explicit chain weights in Appendix A.4; this term is absent from the printed A.35.

Density calculations locate mechanical spinodals, partition the isotherm into monotonic intervals, and solve pressure on intervals with positive compressibility. `"vapor"` selects the lowest-density stable root and `"liquid"` the highest. If only one stable root exists, either request returns that root. `"stable"` selects the minimum Gibbs energy among these roots at the specified composition.

A stable homogeneous density does not establish global mixture stability against composition changes. The state interface does not perform a flash or tangent-plane stability analysis.

Bubble calculations solve pressure equality and both chemical-potential equalities simultaneously. They use analytic Jacobians, damped Newton steps, pure-component saturation estimates, and multiple initial pressures and compositions. Returned phases must have positive mechanical compressibility and distinct packing fractions. Pure composition endpoints use a saturation calculation.

The packing fraction is restricted below pi/(3 sqrt(2)). Fixed-density calculations may return negative pressure or a mechanically unstable state: these are valid evaluations of the homogeneous EOS, identified by `mechanically_stable`. State calculations require positive pressure and a mechanically stable root.

Invalid inputs throw clear exceptions. A missing density root throws an error. An unsuccessful bubble search returns `converged=false`, NaN numerical outputs, and a reason. Near criticality, extremely low saturation pressures, extreme parameter scales, or complex phase behavior can prevent convergence. Bubble results establish the specified vapor-liquid equilibrium equations, without certifying global stability against additional liquid phases.

## Validation and delivery

Run the included tests with:

    julia --project=. -e 'using Pkg; Pkg.test()'

Tests cover input rejection, the exact dilute limit, the analytic hard-sphere limit, thermodynamic derivative identities, chemical potentials from extensive Helmholtz derivatives, component permutation, all twenty supplied public states, and binary bubble equilibrium.

The frozen manifest is `submission.toml`; its entry file is `src/PCSAFT.jl`, module `PCSAFT`. A reasoning-based self-review checked coefficient transcription, SI conversion, differentiation rules, fugacity identities, entropy references, root selection, and rejection of trivial bubble solutions. No tools, compilation, or test execution were available during preparation; the included tests have not been run.
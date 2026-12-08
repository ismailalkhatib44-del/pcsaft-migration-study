# GrossPCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one or two components, using explicit parameters and Julia standard libraries.

The implementation follows Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887, and the supplied Joachim Gross Fortran routines. It retains the full-precision dispersion coefficients from PERTPAR.

## Loading and usage

From the project directory:

    julia --project=.

Then:

    using GrossPCSAFT

    T = 300.0
    P = 1.0e6
    x = [0.4, 0.6]
    m = [1.0, 2.0020]
    sigma = [3.7039, 3.6184]
    epsilon = [150.03, 208.11]
    mass = [16.0425, 44.0956]
    kij = [0.0 0.0; 0.0 0.0]

    state = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
    pressure = evaluate_pressure(T, state.rho_mol_m3, x, m, sigma, epsilon, kij)
    bubble = bubble_point(200.0, [0.35, 0.65], m, sigma, epsilon, mass, kij)

Alternatively, include `src/GrossPCSAFT.jl` and use `.GrossPCSAFT`. No installation, database, network access, or external executable is required.

## Inputs and outputs

Temperature is K, pressure Pa, and molar density mol/m3. Component inputs are segment number `m`, diameter `sigma_A` in angstrom, energy `epsilon_K = epsilon/kB` in K, and molar mass in g/mol. The mass-density output is kg/m3. Energies are J/mol and entropies J/(mol K).

Composition must be nonnegative and sum to one within 1e-8; only normalization roundoff is corrected. The interaction matrix must be symmetric, with a zero diagonal. Inputs are copied and never mutated. Positive segment numbers and diameters are required; zero energy is supported as the hard-chain limit.

The constants are:

- R = 8.31446261815324 J/(mol K).
- Avogadro constant = 6.02214076e23 mol^-1.
- kB = R/Avogadro constant.
- Number density in angstrom^-3 = molar density × Avogadro constant × 1e-30.

`evaluate_state` returns all contract fields, including `lnphi` and `converged`, plus mass density, residual internal and Gibbs energies, pressure derivative, packing fraction, and the number of mechanically stable roots found.

`evaluate_pressure` evaluates the EOS directly, including at zero density. It may return negative pressure or negative mechanical stiffness for an imposed unstable density; these are identified by `mechanically_stable`. The packing fraction must be below pi/(3 sqrt(2)), with a small numerical margin.

## Residual-property conventions

Let `a = Ares/(RT)` and let `a_T` denote its temperature derivative at fixed molar density and composition.

- `Ares_J_mol = RT a`.
- `Hres_J_mol = RT[-T a_T + Z - 1]`.
- `Sres_J_mol_K = -R[a + T a_T]`.
- `Sres_TP_J_mol_K = Sres_J_mol_K + R log(Z)`.
- `Gres_J_mol = RT[a + Z - 1 - log(Z)]`.
- Fugacity coefficients use `lnphi_i = mu_i_res/(RT) - log(Z)`.

The supplied public entropy values use the fixed-temperature, fixed-density departure. Therefore that convention is used for the required `Sres_J_mol_K` output. The separate `Sres_TP_J_mol_K` follows Appendix A.47–A.48 and satisfies `Gres = Hres - T Sres_TP`. This distinction is material: for PUB-03, the public entropy is approximately -0.2367 J/(mol K), while adding `R log(Z)` gives approximately -0.393 J/(mol K).

`Z` always includes the ideal-gas contribution; it is not the public website's displayed `Z-1`.

## Numerical methods and scope

All EOS derivatives come from a small second-order automatic-differentiation implementation applied to a single residual Helmholtz expression. Density-free moment ratios and `log1p` give a continuous zero-density limit. Temperature differentiation holds physical density fixed. Composition differentiation includes the explicit chain-composition term.

The correction to Appendix A.11 is applied: the complete expression defining C1 is inverted. Deriving properties from Helmholtz energy also avoids the missing explicit chain term in printed A.35 and the uninitialized caloric-output plumbing in the supplied Fortran driver.

Density calculations locate spinodals, refine sampled extrema, and solve bracketed monotonic pressure intervals with safeguarded Newton iterations. `"vapor"` selects the smallest mechanically stable density and `"liquid"` the largest. If only one root exists, both select it. `"stable"` selects minimum Gibbs energy among the homogeneous roots at the specified composition; it does not perform a mixture flash or global phase-stability analysis.

Bubble calculations solve pressure equality and both component chemical-potential equalities using bounded density/composition variables and damped Newton iteration. The equilibrium Jacobian uses finite differences of the analytically differentiated EOS. Initial guesses come from pure EOS saturation calculations, liquid chemical potentials, and deterministic additional starts. Successful solutions require distinct densities, positive pressures, positive stiffness, and verification of the liquid and vapor density branches. Pure composition endpoints are supported.

Invalid inputs raise clear errors. An unsuccessful homogeneous density search raises `CalculationError`. Unsuccessful bubble calculations return `converged=false` with NaN result fields. Finite searches can fail near criticality or for extreme parameters; failure is never labelled convergence. Association, explicit polar interactions, temperature-dependent kij, and global mixture stability are outside this implementation.

## Verification and submission note

Run the supplied tests with:

    julia --project=. -e "using Pkg; Pkg.test()"

Tests cover all 20 supplied public states, fixed-density pressure round trips, independent finite-difference thermodynamic identities, entropy conventions, Gibbs/fugacity consistency, component permutation, input validation, the zero-density limit, pure saturation, and binary bubble equilibrium.

The submission manifest is `submission.toml`; the entry file is `src/GrossPCSAFT.jl`. A reasoning-based review checked equations, coefficient multipliers, units, derivative constraints, entropy conventions, root selection, equilibrium acceptance, and Julia method definitions. Compilation and tests were not executed because the delivery envelope prohibited tools.
# TitanPCSAFT

Self-contained Julia implementation of non-associating PC-SAFT using explicit component parameters. Only the Julia standard library LinearAlgebra is required. Association, polar contributions, and ideal-gas caloric correlations are outside scope.

Start Julia with `julia --project=.` and load `using TitanPCSAFT`. Run the demonstration with `julia --project=. examples/demo.jl`. Run the included checks with `julia --project=. test/runtests.jl`.

Example:

    using TitanPCSAFT
    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    q = evaluate_state(110.0, 5e5, x, m, sigma, epsilon, mass, kij, "liquid")
    p = evaluate_pressure(110.0, q.rho_mol_m3, x, m, sigma, epsilon, kij)
    b = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

Check `converged` before using results.

## Interfaces and units

The manifest is `submission.toml`; its entry file is `src/TitanPCSAFT.jl`, defining module `TitanPCSAFT`.

- `evaluate_state(T, P, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)` returns density, Z, residual Helmholtz energy, enthalpy, entropy, fugacity coefficients, and diagnostics.
- `evaluate_pressure(T, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)` returns pressure, Z, residual Helmholtz energy, and diagnostics.
- `bubble_point(T, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)` returns binary bubble pressure, normalized vapor composition, and both phase densities.

Temperatures are K, pressures Pa, molar densities mol/m³, mass densities kg/m³, energies J/mol, and entropies J/(mol K). As specified by the interfaces, segment diameters are supplied in angstrom and component molar masses in g/mol. Energy parameters are epsilon/k in K.

Constants are R = 8.31446261815324 J/(mol K), N_A = 6.02214076e23 mol⁻¹, and one angstrom = 1e-10 m. The corresponding Boltzmann constant is R/N_A. Binary interaction parameters remain constant during temperature differentiation.

Inputs must be finite, with positive temperature, pressure, component parameters, and molar masses. Compositions must be nonnegative and sum to one within 1e-8; only that rounding tolerance is normalized. The interaction matrix must be symmetric with zero diagonal. Fixed-density evaluation accepts zero density as an analytic limit. Component ordering has no physical significance.

## Thermodynamic conventions

Write a = Ares/(RT), with rho the molar density. All required derivatives come from the same Helmholtz expression:

- Z = 1 + rho da/drho.
- Hres = RT[-T da/dT + Z - 1], with the temperature derivative at fixed rho and composition.
- ln(phi_i) = a + Z - 1 + da/dx_i - sum(x_j da/dx_j) - ln(Z).

Composition derivatives are independent derivatives at fixed molar density before imposing the normalization relation. This includes the chain derivative term missing from printed equation A.35.

The supplied public entropy values follow the equal-temperature, equal-density departure, Sres(T,rho) = -R[a + T da/dT]. The required `Sres_J_mol_K` uses this convention. The additional `Sres_PT_J_mol_K` uses Gross equation A.48: Sres(T,P) = Sres(T,rho) + R ln(Z). Consequently Hres - T Sres(T,P) = Gres(T,P), and Gres/(RT) = sum(x_i ln(phi_i)). No arbitrary reference-state offsets are added.

`Cvres_J_mol_K` is a residual heat capacity, not a total heat capacity. Absolute caloric properties require a separately specified ideal-gas model.

## Numerical behavior

The hard-chain and dispersion Helmholtz expressions follow Gross and Sadowski, Table 1 and Appendix A. Moment ratios and log1p give a regular zero-density limit. An internal second-order forward differentiation algebra supplies thermodynamic derivatives and the bubble solver Jacobian without external packages or finite-difference steps.

Density calculations locate spinodal sign changes, divide the isotherm into monotone intervals, and solve pressure with safeguarded Newton iterations. `"vapor"` selects the lowest mechanically stable density root; `"liquid"` selects the highest. If only one such root exists, both select it. `"stable"` chooses the smallest homogeneous Gibbs energy among those roots at the supplied composition; it does not perform a mixture flash or a global composition stability analysis.

Bubble calculations solve equal pressure and both component chemical potentials in logarithmic densities and vapor composition coordinates. Damped Newton iterations, multiple physical initial estimates, mechanical stability checks, and a final density-branch check reject collapsed single-phase solutions. Binary endpoints use a pure-fluid saturation calculation.

The packing fraction is restricted below pi/(3 sqrt(2)). Root isolation uses a finite grid, so extremely narrow critical-region features can require finer sampling. Exact critical points have no distinct liquid/vapor solution. Invalid inputs raise errors; missing homogeneous roots raise a clear error; unsuccessful bubble calculations return `converged=false`, NaN scalar results, and a message.

## Migration and verification

The implementation preserves the active non-associating model of Daniel Cordier's supplied Titan Fortran code. It replaces database and global-state dependencies with explicit parameters. It uses the reciprocal C1 expression, the squared denominator in the hard-sphere contact function, and complete Helmholtz derivatives. Enthalpy differentiation is performed at fixed density, rather than along a constant-pressure density solution. Mixture mass density uses the mole-fraction-weighted molar mass.

Scientific sources supplied with the task:

- Gross and Sadowski (2001), “Perturbed-Chain SAFT: An Equation of State Based on a Perturbation Theory for Chain Molecules,” Industrial & Engineering Chemistry Research 40, 1244–1260, DOI 10.1021/ie0003887.
- Cordier and colleagues (2021), “Vertical compositional variations of liquid hydrocarbons in Titan’s alkanofers,” together with the supplied PC-SAFT-Titan Fortran implementation and demonstrations.
- The supplied EgiChem state table and disclosed fugacity/bubble reference tables.

The test suite contains all 20 supplied density/caloric states, six fugacity references, and nine bubble references. It also checks invalid inputs, pressure inversion, Helmholtz derivative identities, both entropy conventions, Gibbs/fugacity consistency, permutation invariance, and identical-component reduction. Reference values are confined to tests and are not used by the model.

Finalization note: reasoning-based self-review covered equations, units, derivative algebra, composition constraints, root selection, bubble Jacobians, and Julia project structure. No compilation or tests were executed in this tool-free attempt. The manifest and entry file named above constitute the submission boundary.
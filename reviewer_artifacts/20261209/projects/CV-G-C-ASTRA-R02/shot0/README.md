# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT model for one or two components. It uses explicit parameters and Julia Base only. Association and polar contributions are outside its scope.

The evaluator manifest is `submission.toml`; the entry file is `src/PCSAFT.jl`, defining module `PCSAFT`.

## Usage

From the project directory, start `julia --project=.` and enter:

    using PCSAFT
    x = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    state = evaluate_state(
        298.15, 8e6, x, m, sigma, epsilon, mass, kij, "stable")

    fixed_density = evaluate_pressure(
        298.15, state.rho_mol_m3, x, m, sigma, epsilon, kij)

For a propane/hexane bubble point:

    bubble = bubble_point(
        330.0, [0.5,0.5], [2.0020,3.0576], [3.6184,3.7983],
        [208.11,236.77], [44.0956,86.1754], zeros(2,2))

Check `bubble.converged` before using its pressure and vapor composition. No files, network requests, external programs, or parameter databases are used during calculation.

## Units and conventions

Inputs use K, Pa, and mol/m³. `sigma_A` is in angstrom, `epsilon_K` is epsilon/k in K, and the explicit molar-mass vector is in g/mol. Mass-density output is kg/m³. Compositions must be nonnegative and sum to one within rounding tolerance; they are then normalized. Interaction matrices must be symmetric with zero diagonals.

Constants are R = 8.31446261815324 J/(mol K), Avogadro's constant = 6.02214076e23 mol⁻¹, and one angstrom = 1e-10 m. Internally, molecular number density is in angstrom⁻³. Segment number and diameter must be positive; zero energy is allowed for a hard-sphere reference limit.

`Z` is the full compressibility factor, including the ideal contribution of one. `Ares_J_mol` is the residual molar Helmholtz energy relative to an ideal gas at the same temperature and density. `Hres_J_mol` is the residual molar enthalpy.

There is a reference-state discrepancy between the supplied public entropy table and Appendix A.48. The public values correspond to the same-temperature, same-density ideal-gas entropy reference. To reproduce that observable convention:

- `Sres_J_mol_K = R*(-T*dares_dT - ares)` uses the public table's density reference.
- `Sres_TP_J_mol_K = Sres_J_mol_K + R*log(Z)` supplies Appendix A.48's pressure reference.
- `Gres_J_mol = Hres_J_mol - T*Sres_TP_J_mol_K`.
- `lnphi` contains logarithms of fugacity coefficients at the state's temperature and pressure.

Here `ares = Ares/(RT)`, and its temperature derivative holds molecular density and composition fixed. The distinction is explicit in the returned `entropy_reference` field. For example, the supplied methane PUB-03 values satisfy the density-reference entropy relation; adding R log(Z) changes that reference.

## Numerical behavior

A single residual Helmholtz expression implements Appendix A.3–A.19. A small internal differentiation type supplies exact first and second derivatives of that expression, without finite-difference steps in production homogeneous properties. Composition derivatives are unconstrained before applying Eq. A.33. Moment-ratio formulas and `log1p` provide a regular zero-density limit.

Density calculations locate pressure extrema and solve within mechanically stable monotone intervals using safeguarded Newton iteration. Additional local searches of the pressure slope help resolve narrow spinodal pairs. Packing fractions stay below pi/(3 sqrt(2)).

`"vapor"` selects the lowest-density mechanically stable root; `"liquid"` selects the highest. If there is only one root, both return it. `"stable"` selects the lowest molar Gibbs energy among the homogeneous roots at the requested composition. This is homogeneous root selection, not a general mixture phase-stability or flash calculation.

The binary bubble solver searches pressure and stationary vapor compositions, uses pure-fluid saturation calculations for initialization, and verifies pressure and component fugacity equality. A trivial equal-density solution is rejected. Endpoint compositions and identical components reduce to pure-fluid coexistence.

Invalid inputs raise descriptive exceptions. A failed homogeneous root search raises `CalculationError`; unsuccessful bubble calculations return `converged=false`, NaN outputs, and a message. Finite searches do not guarantee discovery of every possible coexistence solution for extreme parameters or arbitrarily close to criticality. A successful bubble result includes its fugacity and pressure residuals.

Fixed-density pressure evaluation also permits mechanically unstable or negative-pressure EOS states; its `mechanically_stable` field distinguishes them. Its `converged` field indicates successful evaluation, not phase stability.

## Source reconciliation and checks

The implementation retains the full-precision universal constants from the supplied Fortran source and the conventional diameter/energy combining rules. It applies the documented inverse in Eq. A.11. Differentiating the complete Helmholtz expression includes the direct chain composition term absent from the printed Eq. A.35. The legacy driver, COMMON blocks, implicit variables, and uninitialized caloric transfers are replaced with explicit function arguments and returned properties.

Reasoning-based review covered units, coefficient factors, the hard-sphere limit, fixed-density temperature derivatives, unconstrained composition derivatives, Gibbs/fugacity identities, entropy references, density-branch selection, and coexistence residuals.

No compilation or tests were executed in the tool-free delivery environment. The included executable checks cover input validation, zero density, the analytic Carnahan–Starling limit, independent finite-difference thermodynamic identities, component permutation, zero mole fractions, distinct density branches, all 20 supplied public states, and binary bubble coexistence.

Run them with:

    julia --project=. test/runtests.jl

The public values occur only in the test file; calculation code does not identify or special-case public inputs.

Scientific source: J. Gross and G. Sadowski, “Perturbed-Chain SAFT: An Equation of State Based on a Perturbation Theory for Chain Molecules,” Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887, together with the supplied Gross Fortran implementation and frozen public reference packet.
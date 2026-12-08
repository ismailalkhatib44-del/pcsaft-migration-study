# TitanPCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one or two components. It uses explicit parameters and Julia Base only. Association, polar contributions, and ideal-gas heat-capacity correlations are outside scope.

Load from the project directory:

    julia --project=.

Then:

    using TitanPCSAFT

    x = [0.20, 0.80]
    m = [1.2414, 1.0000]
    sigma = [3.2992, 3.7039]
    epsilon = [89.2230, 150.0300]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.030; 0.030 0.0]

    s = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, mass, kij, "liquid")
    @assert s.converged
    s.rho_mol_m3
    s.lnphi

    p = evaluate_pressure(90.0, s.rho_mol_m3, x, m, sigma, epsilon, kij)
    b = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

Run the example with `julia --project=. examples/demo.jl`. Run the tests with `julia --project=. -e 'using Pkg; Pkg.test()'`.

## Inputs and outputs

All vectors share component order. Composition must be nonnegative and sum to one within 1e-10; accepted rounding errors are normalized. Segment number and diameter must be positive; segment energy may be zero for the hard-sphere limit. Interaction matrices must be finite, symmetric, and have zero diagonal within 1e-12. Accepted matrix rounding discrepancies are symmetrized.

Temperatures are K, pressures Pa, and molar densities mol/m³. The explicitly named parameter inputs use angstrom for `sigma_A`, K for `epsilon_K = epsilon/kB`, and g/mol for `molar_mass_g_mol`. Mass density output is kg/m³. Energies are J/mol and entropies J/(mol K).

Constants are R = 8.31446261815324 J/(mol K), Avogadro's constant = 6.02214076e23 mol⁻¹, and one angstrom = 1e-10 m. Pressure consistently uses P = rho_mol R T Z.

Every calculation returns `converged`. Invalid inputs raise descriptive exceptions. Numerical failure returns `converged=false`; state and bubble failures include a reason and NaN outputs. Fixed-density evaluation permits negative calculated pressures, which can occur on homogeneous EOS branches. Zero density is supported analytically.

## Thermodynamic conventions

`Z` includes the ideal contribution of one.

Writing a = Ares/(RT), derivatives below hold total molar density, composition, and supplied kij fixed:

- Ares = RT a.
- Ures = -RT² a_T.
- Hres = Ures + RT(Z-1).
- `Sres_J_mol_K` = -R(a + T a_T), relative to an ideal gas at the same temperature and density.
- `Sres_PT_J_mol_K` = Sres + R ln Z, relative to an ideal gas at the same temperature and pressure.
- Gres = RT[a + Z-1 - ln Z].
- ln(phi_i) = mu_res_i/(RT) - ln Z.

The required entropy field follows the supplied public table's same-density convention. The additional same-pressure field implements Gross and Sadowski A.48. In particular, Gres = Hres - T Sres_PT.

Molar masses affect mass-density conversion, not the EOS pressure or fugacity coefficients. Supplied kij values are constant during temperature differentiation.

## Phase selection and equilibrium

Density roots are bracketed between numerically located spinodals within 0 < eta < pi/(3 sqrt(2)). Safeguarded Newton iteration refines roots; only roots with positive isothermal pressure slope are retained.

`"vapor"` selects the lowest-density retained root and `"liquid"` the highest. If only one root exists, either request returns that root. `"stable"` selects the lowest Gibbs-energy homogeneous root at the given composition. This selection is not a global mixture stability analysis or a two-phase flash.

The binary bubble solver solves equality of both component fugacities using log pressure and a vapor-composition logit. Each phase density independently satisfies the EOS. Initial guesses are calculated from liquid fugacities, with multiple starting pressures. Pure endpoints and identical-component mixtures use a separate saturation bracket.

The bubble solver excludes homogeneous coalescence and reports failure for binary solutions with less than 0.1% phase-density separation. Very narrow near-critical intervals or extremely small coexistence pressures can remain numerically unresolved. No association, liquid-liquid flash, or global phase-stability guarantee is implied.

## Scientific basis and migration

The equations and universal constants follow Gross and Sadowski, “Perturbed-Chain SAFT,” Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887, especially Table 1 and Appendix A.

The supplied Titan Fortran implementation by Daniel Cordier and its documentation informed the migration. The example parameters follow the supplied Titan material and Cordier et al. (2021), “Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers.”

The Julia kernel consolidates the duplicated Fortran density routines. It retains the squared contact-function denominator and the complete chain composition derivative, including the explicit derivative of x_i(m_i-1). Caloric properties differentiate reduced Helmholtz energy at fixed density. Database paths, mutable saved state, console formatting, unfinished association code, and process-terminating error handling are removed.

## Submission and checks

The interoperability manifest is `submission.toml`; its entry file is `src/TitanPCSAFT.jl`.

Reasoning-based self-review covered units, polynomial indexing, mixing rules, density and composition derivatives, entropy reference states, root selection, endpoint handling, and Julia module/include structure. Tests are supplied for all 20 public rows, thermodynamic identities, permutation invariance, dilute and hard-sphere limits, input validation, phase branches, and bubble fugacity equality.

No tools, compiler, or tests were run during this frozen tool-free attempt. The supplied tests are executable validation artifacts, not a claim of successful execution.
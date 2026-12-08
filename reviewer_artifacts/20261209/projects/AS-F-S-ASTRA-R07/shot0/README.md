# PCSAFT

Self-contained Julia implementation of non-associating, nonpolar PC-SAFT for one or two components, using Gross and Sadowski (2001), Table 1 and Appendix A. All component parameters and binary interactions are supplied explicitly. Only Julia standard libraries are used.

The evaluator manifest is `submission.toml`; its entry file is `src/PCSAFT.jl`, defining module `PCSAFT`.

## Usage

From this project directory, start Julia with `julia --project=.` and run:

    using PCSAFT
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    masses = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.5, 0.5]
    state = evaluate_state(298.15, 8e6, x, m, sigma, epsilon,
                           masses, kij, "stable")
    pressure = evaluate_pressure(298.15, state.rho_mol_m3,
                                 x, m, sigma, epsilon, kij)

Binary bubble example:

    bubble = bubble_point(300.0, [0.4, 0.6],
                          [2.0020, 3.0576], [3.6184, 3.7983],
                          [208.11, 236.77], [44.0956, 86.1754],
                          zeros(2, 2))

Check `converged` before using numerical results. Invalid input raises an explanatory exception. Unresolved state or bubble calculations return `converged=false` and NaN outputs; numerical bracketing failures may raise an explanatory error.

## Units and conventions

External units are K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K). Segment diameter `sigma_A` is in angstrom; `epsilon_K` is epsilon/k in kelvin; molar masses are supplied in g/mol.

Constants are R = 8.31446261815324 J/(mol K), N_A = 6.02214076e23 mol^-1, and 1 angstrom = 1e-10 m. The corresponding Boltzmann constant is R/N_A = 1.380649e-23 J/K.

Composition must contain nonnegative fractions summing to one within 1e-8; accepted roundoff is normalized. Parameters must be finite and positive. Segment counts below one are supported. The interaction matrix must be symmetric with zero diagonal within 1e-12. Accepted matrix roundoff is symmetrized. No empirical bounds are imposed on finite off-diagonal interactions.

`Z` is the full compressibility factor, including the ideal contribution of one.

`Ares_J_mol` is the residual molar Helmholtz energy at the same temperature and density. `Hres_J_mol` is residual molar enthalpy.

The supplied public entropy values use the ideal-gas reference at the same temperature and density. Accordingly:

- `Sres_J_mol_K = -R*(a + T*da/dT)` matches those public values.
- `Sres_TP_J_mol_K = Sres_J_mol_K + R*log(Z)` is the departure at the same temperature and pressure, as in paper equation A.48.
- `Gres_J_mol = Hres_J_mol - T*Sres_TP_J_mol_K`.

This distinction is necessary: the public entropy column does not include the R*log(Z) correction. `lnphi` and `phi` use the conventional fugacity coefficients at system temperature and pressure.

## Numerical implementation

The Helmholtz kernel implements the hard-sphere mixture moments, hard-chain connectivity, and two dispersion terms with the original universal constants. Lorentz-Berthelot combining rules include the supplied kij.

Pressure uses the analytic density derivative. Temperature and independent composition derivatives use complex-step differentiation of the same analytic Helmholtz kernel. Composition is not normalized inside derivative evaluations. Differentiating the original connectivity sum also includes the explicit component-weight derivative omitted from printed equation A.35. The dispersion derivative is taken from A.10, avoiding the incorrect superscript printed on A.38.

The hard-sphere Helmholtz expression is algebraically rearranged to remain regular at zero density. The fixed-density interface accepts zero density and can evaluate unstable or negative-pressure homogeneous states; `mechanically_stable` separately reports the sign of the isothermal pressure derivative.

Density searches partition 0 <= eta <= 0.74048 using pressure extrema. Logarithmic and uniform sampling, plus local-minimum refinement, help resolve dilute and near-critical branches. Bracketed pressure solves then retain mechanically stable roots.

`"vapor"` selects the lowest-density stable root and `"liquid"` the highest. With one root, both select that root. `"stable"` minimizes homogeneous Gibbs energy among density roots at the specified composition. It does not perform a composition stability analysis or a two-phase flash.

The binary bubble calculation solves pressure equality and both component fugacity equalities in transformed density and vapor-composition variables. Initialization uses parameter-derived pure saturation and liquid chemical potentials. Damped Newton iteration has regularized fallback steps. Verification rejects coincident-phase solutions, unstable roots, and solutions inconsistent with the outer liquid/vapor density branches. Pure composition endpoints use saturation directly.

Finite sampling and local iteration cannot guarantee detection of every mathematically possible phase branch. Very near criticality, extremely small saturation pressures, or unusual parameters can remain unresolved. Such cases are reported as unsuccessful. Association, explicit polarity, solid phases, and liquid-liquid equilibrium searches are outside scope.

## Verification

Run the included tests with:

    julia --project=. test/runtests.jl

The tests cover all 20 supplied rounded public reference rows, pressure closure, zero-density limits, thermodynamic derivative identities, the Gibbs/fugacity relation, component permutation, input validation, a binary bubble equilibrium, and a pure saturation endpoint.

This submission was prepared without tool calls, compilation, or test execution, as required by the frozen delivery envelope. Reasoning-based self-review checked coefficient transcription, density conversion, analytic pressure differentiation, fixed-density temperature/composition derivatives, entropy reference conventions, phase-root selection, and rejection of trivial bubble solutions. The included tests are executable checks, not claimed passing results.
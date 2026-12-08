# PCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one or two components, using explicit parameters and Julia standard libraries.

The interoperability manifest is `submission.toml`. Its entry file is `src/PCSAFT.jl`, defining module `PCSAFT`.

## Usage

From the project directory, start Julia with `julia --project=.`:

    using PCSAFT

    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.5, 0.5]

    state = evaluate_state(298.15, 8e6, x, m, sigma, epsilon,
                           mass, kij, "stable")

    fixed = evaluate_pressure(298.15, state.rho_mol_m3, x,
                              m, sigma, epsilon, kij)

    bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

Always inspect `converged`. Invalid inputs raise descriptive errors; failed searches return `converged=false` and NaN result fields.

Inputs use K, Pa, mol/m³, angstrom for `sigma_A`, K for `epsilon_K = epsilon/k`, and g/mol for the explicitly named molar-mass input. Outputs use SI. Compositions must be nonnegative and sum to one within 1e-8; rounding deviations within that tolerance are normalized. Component order is preserved, including in fugacity and vapor-composition outputs.

The implementation uses R = 8.31446261815324 J/(mol K) and Avogadro's constant 6.02214076e23 mol⁻¹. Internal molecular number density is molar density multiplied by 6.02214076e-7, giving molecules/angstrom³. Molar masses affect only mass-density conversion.

## Thermodynamics and conventions

The residual Helmholtz energy follows Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, Table 1 and Appendix A. It includes hard-sphere, chain-connectivity, and first- and second-order dispersion terms. The mixing rules use arithmetic segment diameters and geometric energy parameters multiplied by `(1-kij)`. Association and explicit polar terms are excluded.

`Z` is the total compressibility factor, including the ideal contribution of one. It is not the public website's displayed `Z-1`.

Writing alpha = Ares/(RT), derivatives are taken at fixed molar density and composition:

- Ares = RT alpha.
- Ures = -RT² alpha_T.
- Hres = Ures + RT(Z-1).
- Sres at fixed density = -R(alpha + T alpha_T).
- Sres at fixed pressure = Sres at fixed density + R log(Z).
- Gres at fixed pressure = RT[alpha + Z-1 - log(Z)].

The supplied public entropy rows use the fixed-density convention. Therefore `Sres_J_mol_K` returns that convention. `Sres_TP_J_mol_K` separately returns the fixed-pressure convention in paper equation A.48. This distinction is necessary to reproduce the supplied caloric table.

Fugacity coefficients are obtained from composition derivatives of the complete Helmholtz expression, followed by the mole-fraction projection and subtraction of log(Z). Internal composition derivatives do not renormalize the perturbed mole fractions. Differentiating the full chain contribution also includes its explicit composition prefactor.

Temperature and composition derivatives use complex-step differentiation of analytic expressions. Pressure uses the analytic density derivative. The hard-sphere expression is rearranged to retain its zero-density limit, and logarithms use `log1p`.

## Solvers and scope

Pressure inversion partitions each isotherm at detected spinodals and brackets its mechanically stable density roots. `"vapor"` selects the lowest-density root; `"liquid"` selects the highest-density root. Either returns the sole root when only one exists. `"stable"` selects the lowest homogeneous Gibbs-energy root at the supplied composition.

This homogeneous selection is not a general mixture flash or a global composition-stability analysis.

Bubble calculations simultaneously solve equal pressure and equal component chemical potentials in logarithmic densities and vapor-composition coordinates. They use damped Newton iteration, regularized fallback steps, and multiple parameter-derived initial guesses. Returned solutions require positive pressure, distinct positive densities, positive mechanical slopes, and small equilibrium residuals. Pure endpoints are supported.

Packing fractions are restricted below pi/(3 sqrt(2)). The finite spinodal scan and multiple-start coexistence search do not guarantee detection of every root for pathological parameters, very narrow near-critical branches, or systems with competing liquid phases. An unsuccessful search is reported explicitly. A merged critical-point solution is not reported as a distinct bubble point.

## Validation and delivery note

Run the included checks with:

    julia --project=. test/runtests.jl

The tests cover all 20 supplied density/caloric rows, six fugacity references, nine bubble references, pressure inversion, Helmholtz-pressure consistency, Gibbs/fugacity identities, entropy conventions, component permutation, the zero-density limit, and invalid inputs. Reference numbers appear only in tests.

This submission was prepared under the tool-free envelope. No Julia compilation or tests were executed. Reasoning-based review checked coefficient transcription, units, density derivatives, chain composition derivatives, entropy reference states, phase selection, solver failure reporting, and manifest/source consistency.
# GrossPCSAFT

A self-contained Julia implementation of the non-associating PC-SAFT equation of state for pure fluids and binary mixtures. The implementation follows Gross and Sadowski (2001), *Industrial & Engineering Chemistry Research* 40, 1244–1260, and the supplied Gross Fortran property routines.

## Loading

Start Julia in the project directory with `julia --project=.` and run

    using GrossPCSAFT

The evaluator manifest is `submission.toml`. Its entry file is `src/GrossPCSAFT.jl`. The package has no external dependencies.

## Example

The following example uses explicit nitrogen and methane parameters.

    T = 298.15
    P = 8.0e6
    x = [0.5, 0.5]
    m = [1.2414, 1.0000]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    K = [0.0 0.030; 0.030 0.0]

    state = evaluate_state(T, P, x, m, sigma, epsilon, mass, K, "stable")
    state.rho_mol_m3
    state.Z
    state.lnphi
    state.Hres_J_mol

    fixed = evaluate_pressure(T, state.rho_mol_m3, x, m, sigma, epsilon, K)
    fixed.P_Pa

For a pure fluid, use one-element parameter vectors, `[1.0]` for composition and `zeros(1,1)` for the interaction matrix.

An example bubble calculation for propane and n-hexane is

    b = bubble_point(300.0, [0.4, 0.6],
                     [2.0020, 3.0576], [3.6184, 3.7983],
                     [208.110, 236.770], [44.0956, 86.1754],
                     zeros(2,2))
    if b.converged
        display((b.P_Pa, b.y_vapor))
    end

## Units and conventions

- Temperature is in K and pressure in Pa.
- Molar density is in mol/m³ and mass density in kg/m³.
- The molecular parameters are dimensionless segment count, segment diameter in Å and epsilon divided by Boltzmann's constant in K.
- Input molar masses are in g/mol. The interaction matrix is dimensionless, symmetric and has zero diagonal.
- Energies are in J/mol and entropies in J/(mol K).
- `R = 8.31446261815324` J/(mol K) and `NA = 6.02214076e23` mol⁻¹. Number density in Å⁻³ is molar density multiplied by `NA * 1e-30`.
- `Z` includes the ideal-gas contribution. `lnphi` contains natural logarithms of the component fugacity coefficients.
- `Ares_J_mol` is the residual Helmholtz energy at the specified temperature and density. `Sres_J_mol_K` uses the same temperature-density reference, consistent with the supplied public results. The additional `Sres_TP_J_mol_K` includes the `R log(Z)` correction in Appendix A.47. `Gres_J_mol` uses the temperature-pressure reference.

## Numerical approach

The implementation retains the full-precision dispersion coefficients from `PERTPAR`, including the second-series row multipliers and the reciprocal correction to equation A.11. The hard-sphere expression is rearranged to remain finite in the zero-density limit.

Local second-order forward differentiation provides density, temperature and composition derivatives from a common Helmholtz energy expression. Binary fugacity coefficients use the constrained composition derivative and the chemical-potential projection in equation A.33.

The density solver locates increasing pressure branches and uses bracketed Newton iterations. `"vapor"` chooses the lowest mechanically stable root, `"liquid"` the highest, and `"stable"` the root with minimum Gibbs energy at the prescribed composition. A single available root serves all three selectors. This homogeneous-state selection does not perform a compositional flash.

The bubble solver uses damped Newton iterations in logarithmic densities and vapor composition odds. It verifies pressure, component equilibrium, density separation and local stability, then checks the outer density branches independently. Pure binary endpoints are supported. Near criticality or outside the coexistence region, it can return `converged=false` with NaN outputs. The solver does not establish global stability against every possible competing liquid phase.

Invalid inputs raise descriptive exceptions. Fixed-density evaluations retain the signed equation-of-state pressure, including within mechanically unstable regions. Packing fractions above the close-packing bound are rejected.

## Verification

Run `julia --project=. test/runtests.jl` from the project directory.

The included tests cover all 20 supplied public reference states, pressure round trips, Helmholtz derivative identities, component permutation, density branches, binary fugacity equality, the dilute limit and input validation. The public values appear only in the tests.

The one-shot submission received a reasoning-based review of the equations, derivative propagation, units, coefficient transcription, entropy references and interface definitions. Compilation and numerical tests were not executed before submission.
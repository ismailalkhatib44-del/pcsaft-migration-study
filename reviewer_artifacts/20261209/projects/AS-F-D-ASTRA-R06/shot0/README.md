# PCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one or two components, based on Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, Table 1 and Appendix A.

The implementation accepts explicit component parameters. It contains no compound database, external thermodynamic calls, or runtime reference-result lookup. Association and explicit polar contributions are outside scope.

## Loading

From this project directory:

    julia --project=.

Then:

    using PCSAFT

The evaluator can instead include `src/PCSAFT.jl` directly and use the resulting `PCSAFT` module. `submission.toml` identifies that entry file, module, and the three required functions.

Only the Julia standard library is used. `LinearAlgebra` supports the bubble solver; `Test` is used by the self-tests.

## Inputs and units

All component vectors follow the same order. Supported component counts are one and two.

- Temperature: K.
- Pressure: Pa.
- Molar density: mol/m³.
- Segment count `m`: positive, dimensionless; values below one are allowed.
- Segment diameter `sigma_A`: Å.
- Segment energy `epsilon_K`: epsilon/k in K.
- Molar mass: g/mol.
- `x`: nonnegative mole fractions summing to one within 1e-8.
- `kij`: finite symmetric matrix with zero diagonal.

Small accepted composition roundoff is normalized at the public API boundary. Internal composition derivatives do not normalize their independent variables.

Constants are `R = 8.31446261815324 J/(mol K)` and `N_A = 6.02214076e23 mol⁻¹`. Molecular number density in Å⁻³ is molar density times `N_A * 1e-30`. The corresponding Boltzmann constant is `R/N_A`.

## Homogeneous state

    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    masses = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.5, 0.5]

    state = evaluate_state(
        298.15, 8e6, x, m, sigma, epsilon, masses, kij, "stable"
    )

Required outputs are `rho_mol_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`, `lnphi`, and `converged`. Fugacity coefficients can be obtained as `exp.(state.lnphi)`.

Additional outputs include mass density in kg/m³, pressure-reference residual entropy, residual Gibbs energy, packing fraction, and the pressure residual.

Phase selection uses mechanically admissible homogeneous roots:

- `"vapor"` selects the lowest density.
- `"liquid"` selects the highest density.
- `"stable"` selects the minimum molar Gibbs energy at the supplied composition.

If only one admissible root exists, all selections use it. Stable homogeneous-root selection is not a composition-changing mixture flash or a global phase-stability calculation.

## Fixed-density pressure

    pressure = evaluate_pressure(
        298.15, 1000.0, x, m, sigma, epsilon, kij
    )

Outputs are `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

Zero density returns the ideal limiting values. A finite negative pressure or negative Z can be returned when evaluating an unstable homogeneous density; fixed-density convergence does not imply phase stability.

## Binary bubble point

    m = [2.0020, 3.0576]
    sigma = [3.6184, 3.7983]
    epsilon = [208.110, 236.770]
    masses = [44.0956, 86.1754]

    bubble = bubble_point(
        350.0, [0.4, 0.6], m, sigma, epsilon, masses, zeros(2, 2)
    )

Outputs include `P_Pa`, normalized `y_vapor`, `rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`.

The solver enforces pressure equality and both component fugacity equalities. It uses EOS-derived initial estimates and multiple damped Newton searches. Accepted solutions must use distinct mechanically stable liquid and vapor density branches. Pure-composition endpoints and one-component saturation calls are also supported.

No result is asserted when a distinct solution is absent or the numerical search fails. Very near criticality, phases separated by at most 1e-6 in packing fraction are treated as unresolved.

## Residual-property conventions

Let `a = Ares/(RT)` and let temperature derivatives hold molar density and composition fixed.

- `Ares_J_mol = RT a`.
- `Hres_J_mol = RT[-T da/dT + Z - 1]`.
- `Sres_J_mol_K = R[-a - T da/dT]`.
- `Sres_TP_J_mol_K = Sres_J_mol_K + R log(Z)`.

The required entropy output follows the fixed-density ideal-gas reference indicated by the supplied public values. The separately named pressure-reference entropy follows equation A.48. Consequently:

    Hres = Ares + T*Sres + R*T*(Z - 1)

`Z` is the full compressibility factor. The supplied public calculator's displayed “compressibility factor” is Z minus one.

Fugacity uses equations A.32–A.33, including the subtraction of `log(Z)`. Differentiating the complete Helmholtz expression includes the explicit derivative of the chain composition weight missing from the printed A.35. The dispersion derivative is taken from the dispersion Helmholtz contribution, despite the hard-sphere label on printed A.38.

## Numerical behavior

The density solver searches packing fractions below pi/(3 sqrt(2)), detects pressure stationary points, and refines bracketed roots. A shallow-minimum refinement helps locate narrow subcritical loops. Analytic pressure and first-order forward differentiation share the same Helmholtz kernel.

Invalid dimensions, nonfinite inputs, nonpositive temperature or state pressure, invalid composition, negative density, and packing fractions above the admissible limit raise `ArgumentError`.

Numerical failures return `converged=false`, diagnostic `message`, and NaN property fields. Inspect `converged` before using results. A failed bubble search does not prove that no equilibrium exists.

## Self-checks and delivery status

Run:

    julia --project=. -e "using Pkg; Pkg.test()"

The test suite includes the 20 supplied public states with rounding-aware tolerances, pressure round trips, finite-difference thermodynamic and chemical-potential checks, component permutation, zero and dilute density limits, invalid inputs, absent components, and pure/binary equilibrium residual checks.

The public parameter values and reference results occur only in the tests. They are not read by the EOS implementation.

This artifact was reviewed through reasoning only under the tool-free delivery envelope. It has not been compiled or executed, and no test or evaluator feedback was available. The submission manifest is `submission.toml`; the loadable entry file is `src/PCSAFT.jl`.
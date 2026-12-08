# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT equation for one or two components. Inputs are explicit parameters;
there is no compound database, external thermodynamic library, or runtime
dependency outside Julia Base.

The interoperability manifest is `submission.toml`. Its entry file is
`src/PCSAFT.jl`, defining module `PCSAFT`.

## Use

From the project directory, start Julia with `julia --project=.`:

    using PCSAFT

    m = [1.0, 2.0020]
    sigma = [3.7039, 3.6184]
    epsilon = [150.03, 208.11]
    masses = [16.0425, 44.0956]
    kij = zeros(2, 2)
    x = [0.4, 0.6]

    state = evaluate_state(
        340.0, 2e6, x, m, sigma, epsilon, masses, kij, "stable")

    pressure = evaluate_pressure(
        340.0, state.rho_mol_m3, x, m, sigma, epsilon, kij)

A binary propane/hexane bubble calculation:

    bubble = bubble_point(
        300.0, [0.5, 0.5],
        [2.0020, 3.0576], [3.6184, 3.7983], [208.11, 236.77],
        [44.0956, 86.1754], zeros(2, 2))

    if bubble.converged
        println((bubble.P_Pa, bubble.y_vapor))
    else
        println(bubble.message)
    end

Alternatively, `include("src/PCSAFT.jl"); using .PCSAFT` loads the module
without package installation.

## Units and property conventions

Inputs use K, Pa, mol/m³, segment number, sigma in angstrom, epsilon/k in K,
and the contract's molar-mass argument in g/mol. Returned dimensional
properties use SI: mol/m³, kg/m³, J/mol, and J/(mol K).

Constants are R = 8.31446261815324 J/(mol K) and
Avogadro's constant = 6.02214076e23 mol⁻¹. Internally, number density is
rho_mol_m3 times 6.02214076e-7 molecules/angstrom³. Julia's pi is used.

The returned Z is the full compressibility factor, including the ideal-gas
contribution of one. `lnphi` contains natural logarithms of fugacity
coefficients; ordinary coefficients can be obtained with `exp.(state.lnphi)`.

The supplied public entropy values use an ideal gas at the same temperature
and density. Accordingly, the contract field `Sres_J_mol_K` returns

    Sres(T,rho) = R*(-a - T*da/dT)

where a = Ares/(R*T), and the temperature derivative holds density and
composition fixed. The additional field `Sres_TP_J_mol_K` returns

    Sres(T,P) = Sres(T,rho) + R*log(Z)

as in Appendix A.48. These references differ measurably for dense states.
The distinction can be checked directly from the public rows using

    Hres = Ares + T*Sres(T,rho) + R*T*(Z-1).

`Gres_TP_J_mol` uses the same-temperature, same-pressure ideal-gas reference,
and satisfies Hres − T*Sres_TP = Gres_TP and
Gres_TP/(R*T) = sum(x .* lnphi). No ideal-gas heat-capacity model is implied.

## Numerical methods and scope

A single Helmholtz-energy expression implements Appendix A.4–A.19,
including temperature-dependent segment diameters and Lorentz–Berthelot
combining rules. An internal second-order directional differentiation type
provides pressure, pressure slope, temperature derivatives, and unconstrained
composition derivatives. Fugacity follows the projection in A.33.
Polynomial evaluation uses Horner's rule, and density factors are cancelled
analytically to support the exact zero-density limit.

The pressure solver finds spinodals and brackets roots on mechanically
stable isotherm intervals. Logarithmic and linear density grids are
supplemented by local slope-minimum searches. Root inversion combines Newton
steps with bisection.

For homogeneous states, `"vapor"` selects the smallest available stable
density root, `"liquid"` the largest, and `"stable"` the root with the
smallest homogeneous molar Gibbs energy. If only one stable root exists,
all three selections return that root. `"stable"` does not perform mixture
phase splitting or a global tangent-plane stability analysis.

The binary bubble solver uses positive pressure and a logistic vapor
composition. It solves both component log-fugacity equalities with damped
Newton iterations, regularized directions, and successive substitution.
Initial guesses come from liquid fugacities and, when available, computed
pure saturation pressures. Pure composition endpoints are supported.

Bubble results require separate liquid and vapor densities, positive
mechanical slopes, and converged fugacity equalities. Density ratios at or
below 1.001 are rejected to avoid reporting the trivial homogeneous solution.
Consequently, extremely near-critical bubble points may return
`converged=false`. The solver has bounded iterations and a 1,400-evaluation
search budget; it does not guarantee all VLE solutions for arbitrary
strongly nonideal parameters and does not solve LLE or three-phase equilibria.

Packing fractions must be below pi/(3*sqrt(2)), with a small numerical
margin. Fixed-density evaluation can return negative pressure or a negative
pressure slope where the homogeneous EOS predicts them; it reports
`mechanically_stable` separately from successful equation evaluation.

Invalid inputs raise `ArgumentError`. Failed state inversions raise
`ConvergenceError`. Unsuccessful bubble searches return `converged=false`,
NaN property fields, and a diagnostic message.

## Migration decisions

The supplied Fortran routines and Gross and Sadowski,
*Industrial & Engineering Chemistry Research* 40 (2001), 1244–1260,
DOI 10.1021/ie0003887, provide the scientific basis.

- The full inverse required in A.11 is included, as noted in the source.
- Composition differentiation includes the direct derivative of the chain
  logarithm, which is missing from the printed A.35 but present in the
  supplied Fortran.
- The expression labelled as a hard-sphere derivative in printed A.38 is
  treated as the dispersion derivative.
- Mutable COMMON blocks, fixed work-array dimensions, file-driven input,
  the interrupted legacy driver, inconsistent TEST declarations, and
  unpropagated caloric outputs are replaced by explicit function arguments
  and returned values.
- Legacy coefficient precision is retained, while physical constants follow
  the submission contract.
- Association, explicit polar terms, and temperature-dependent kij are
  outside scope.

## Self-checks and delivery status

Run the included checks with:

    julia --project=. test/runtests.jl

They cover all 20 supplied public states, pressure inversion, entropy
reference identities, temperature and density derivatives, fugacity from
mole-number derivatives, component-order invariance, invalid inputs,
the dilute limit, and bubble fugacity closure. Public reference values
appear only in the test file.

This delivery was prepared under the frozen tool-free envelope. No Julia
process, compiler, browser, or tests were run. Reasoning-based review checked
the coefficient transcription, differentiation rules, unit conversion,
entropy-reference distinction, zero-density algebra, root-selection logic,
and convergence/failure paths. The included tests remain unexecuted.
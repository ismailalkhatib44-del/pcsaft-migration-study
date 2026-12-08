# GrossPCSAFT

A self-contained Julia implementation of non-associating Gross–Sadowski
PC-SAFT for one or two explicit components. Runtime code uses only Julia
Base; tests use the standard-library `Test` module.

The manifest is `submission.toml`. Its entry file is `src/GrossPCSAFT.jl`,
defining module `GrossPCSAFT`.

Run `julia --project=. examples/basic.jl`, or start Julia with
`julia --project=.` and use `using GrossPCSAFT`. Alternatively, include
the entry file directly and use `using .GrossPCSAFT`.

## Interfaces and units

The exported functions are:

- `evaluate_state(T, P, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)`
- `evaluate_pressure(T, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`
- `bubble_point(T, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)`

For example:

    using GrossPCSAFT
    state = evaluate_state(
        298.15, 1.0e6, [1.0], [1.0], [3.7039], [150.03],
        [16.0425], zeros(1, 1), "stable"
    )
    state.converged || error(state.message)
    println(state.rho_mol_m3)
    println(exp.(state.lnphi))

Temperature is K, pressure is Pa, and molar density is mol/m³.
Segment number `m` is dimensionless, `sigma_A` is angstrom, and
`epsilon_K` is epsilon/k in kelvin. Molar-mass input is g/mol; the
additional mass-density output is kg/m³. Energies are J/mol and entropy
is J/(mol K).

Vectors must share component order and have one or two entries.
Compositions must be finite, nonnegative, and sum to one within `1e-10`;
only that rounding discrepancy is normalized. Component parameters and
molar masses must be finite and positive. The symmetric, finite `kij`
matrix must have zero diagonal. Values below one for `m` are supported.
Invalid inputs raise clear exceptions.

Constants are `R = 8.31446261815324 J/(mol K)` and
`N_A = 6.02214076e23 mol⁻¹`; `k_B = R/N_A`.
Internal molecular density is in angstrom⁻³:

    rho_number = rho_mol_m3 * N_A * 1e-30

Calculations use Float64.

## Entropy convention and bounded repair

The disclosed entropy discrepancies are explained by the ideal-gas
reference state. The supplied public entropy values use a reference
at the same temperature and density. The previous artifact returned
entropy relative to an ideal gas at the same temperature and pressure.
Equation A.47 of the supplied paper relates these quantities:

    Sres(T,P) = Sres(T,rho) + R*log(Z)

The repair returns the same-density quantity in `Sres_J_mol_K`.
The same-pressure quantity remains available explicitly as
`Sres_TP_J_mol_K`. This is a general thermodynamic conversion without
fitted corrections or case recognition. The EOS, derivatives, pressure
and density solvers, enthalpy, fugacities, and equilibrium solver are
unchanged.

Let `a = Ares/(RT)`, with `a_T` evaluated at fixed density and
composition. The output definitions are:

    Z = 1 + rho * da/drho
    Ares_J_mol = R*T*a
    Hres_J_mol = R*T*(-T*a_T + Z - 1)
    Sres_J_mol_K = R*(-T*a_T - a)
    Sres_TP_J_mol_K = R*(-T*a_T - a + log(Z))
    Gres_J_mol = R*T*(a + Z - 1 - log(Z))

Thus Helmholtz energy and the required entropy field use the
same-density ideal-gas reference. Gibbs energy uses the same-pressure
reference. Consistent identities are:

    Hres - T*Sres_TP = Gres
    Hres - T*Sres = Ares + R*T*(Z - 1)
    sum(x .* lnphi) = Gres/(R*T)

`Z` is the full compressibility factor. Fugacity coefficients are
returned as `lnphi`, including unconstrained composition derivatives
and the weighted projection in equation A.33. Zero-composition
components retain infinite-dilution fugacity coefficients.

## Density branches and equilibrium

The pressure routine supports zero density exactly. It can also
evaluate mechanically unstable or negative-pressure states at positive
density, returning `mechanically_stable`. Its `converged` flag indicates
finite evaluation, not thermodynamic stability.

Density inversion isolates turning points on a combined logarithmic
and linear packing-fraction grid, then uses safeguarded Newton iteration
on monotonic intervals. Packing fractions remain below
`pi/(3*sqrt(2))`.

`"vapor"` selects the lowest mechanically stable density root and
`"liquid"` the highest. With one root, both select it.
`"stable"` selects minimum homogeneous molar Gibbs energy at the given
composition; this is not a global mixture flash.

Binary bubble calculations solve both component fugacity equalities in
log pressure and vapor log-composition ratio, recomputing density roots
for each phase. Damping, several initial estimates, and successive
substitution supplement Newton iteration. Pure saturation calculations
supply initial estimates and handle pure endpoints.

A bubble result requires logarithmic fugacity residuals below `2e-8`,
distinct phases, and a nonsingular equilibrium Jacobian. Solutions with
less than `1e-4` relative density or packing-fraction separation are
not accepted. Unresolved calculations return `converged=false`,
explanatory text, and NaN result fields.

Root isolation and equilibrium searches are finite procedures.
Extremely narrow critical regions or difficult parameter combinations
may return failure. A converged bubble result establishes the stated
liquid–vapor equilibrium equations, without establishing global
stability against a separate liquid phase.

## Scientific source

The equations follow the supplied Gross and Sadowski paper,
*Industrial & Engineering Chemistry Research* **40** (2001), 1244–1260,
DOI 10.1021/ie0003887, particularly Appendix A, and `PC_SAFT_PROP.f`.

The implementation retains the Fortran dispersion coefficients at their
supplied precision and uses temperature-independent Lorentz–Berthelot
mixing parameters. Association and polar terms are outside scope.

The reciprocal missing from the printed right-hand side of A.11 is
included, as corrected in the Fortran comments. Composition derivatives
include the entire hard-chain expression and its explicit component
chain term. Temperature derivatives act on the same Helmholtz expression
at fixed molecular density.

Pressure is analytic. Temperature and composition derivatives use
complex-step differentiation; pressure slopes use the same technique.
The bubble solver uses finite differences for its branch-dependent
equilibrium Jacobian.

## Self-checks and finalization

Run `julia --project=. -e 'using Pkg; Pkg.test()'`, or
`julia --project=. test/runtests.jl`. Run
`julia --project=. examples/audit_public.jl` to print differences against
all 20 supplied public rows.

Tests cover input rejection, the ideal limit, public densities,
compressibility and entropy, pressure closure, independent Helmholtz
derivatives, both entropy conventions, caloric identities, component
permutation, pure saturation, and binary fugacity equality. Public data
are confined to test/audit files and never read by the EOS implementation.

The repair was reviewed algebraically against equations A.47–A.50 and
the disclosed entropy differences. No tools, compilation, or numerical
tests were run during this tool-free repair. The complete project,
manifest `submission.toml`, entry file `src/GrossPCSAFT.jl`, and runnable
self-checks are included for the runner.
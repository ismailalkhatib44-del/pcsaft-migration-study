# GrossPCSAFT

A self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT equation of state for one or two explicit components. It uses only
Julia Base at runtime; the tests use the standard-library `Test` module.

The interoperability manifest is `submission.toml`. Its entry file is
`src/GrossPCSAFT.jl`, defining module `GrossPCSAFT`.

From this directory, run `julia --project=. examples/basic.jl`.
Use `using GrossPCSAFT` in a Julia session started with `julia --project=.`.
The entry file can alternatively be included directly, followed by
`using .GrossPCSAFT`.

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
`epsilon_K` is epsilon/k in kelvin. Following the explicit interface,
molar-mass input is g/mol; the additional mass-density output is kg/m³.
Energies are J/mol and entropy is J/(mol K).

Vectors must share component order and have one or two entries.
Compositions must be finite, nonnegative, and sum to one within `1e-10`;
only that rounding discrepancy is normalized. Component parameters and
molar masses must be finite and positive. The symmetric, finite `kij`
matrix must have zero diagonal. Values below one for `m` are supported.
Invalid inputs raise clear exceptions.

Constants are `R = 8.31446261815324 J/(mol K)` and
`N_A = 6.02214076e23 mol⁻¹`; `k_B = R/N_A`.
Internal molecular density is in angstrom⁻³, converted using
`rho_number = rho_mol_m3 * N_A * 1e-30`.
Calculations use Float64.

## Thermodynamic conventions

Let `a = Ares/(RT)` denote reduced molar residual Helmholtz energy at
the specified temperature and density. With derivatives at fixed density
and composition:

    Z = 1 + rho * da/drho
    Ares = R*T*a
    Hres = R*T*(-T*da/dT + Z - 1)
    Sres = R*(-T*da/dT - a + log(Z))
    Gres = R*T*(a + Z - 1 - log(Z))

Entropy and Gibbs residuals refer to an ideal gas at the same T and P.
Helmholtz residual energy refers to the same T and density.
`Z` is the full compressibility factor, not `Z - 1`.

Fugacity coefficients are returned as `lnphi`. Their calculation includes
unconstrained composition derivatives and the mole-fraction-weighted
projection in paper equation A.33. Zero-composition components retain
well-defined infinite-dilution fugacity coefficients.

The pressure routine supports zero density exactly. At positive fixed
density it also evaluates mechanically unstable or negative-pressure
states, returning an additional `mechanically_stable` flag. Its
`converged` flag indicates finite evaluation, not thermodynamic stability.

## Density branches and equilibrium

Density inversion isolates turning points on a combined logarithmic and
linear packing-fraction grid, then uses safeguarded Newton iteration on
monotonic intervals. Packing fractions are restricted below
`pi/(3*sqrt(2))`.

`"vapor"` selects the lowest mechanically stable density root and
`"liquid"` the highest. If only one such root exists, both select it.
`"stable"` selects the lowest homogeneous molar Gibbs energy among the
roots at the given composition. For mixtures, this is not a global flash
or a test against all possible phase splits.

Binary bubble calculations solve both component fugacity equalities in
log pressure and vapor log-composition ratio. Density roots are recomputed
for each phase. Damping, several initial estimates, and successive
substitution supplement Newton iteration. Pure-component saturation
calculations provide initial estimates and handle pure endpoints.
No component-name lookup or public-case recognition occurs in the model.

A bubble result is accepted only when both logarithmic fugacity residuals
are below `2e-8`, the phases are distinct, and the equilibrium Jacobian is
not singular. Nearly critical solutions with less than `1e-4` relative
separation in density or packing fraction are deliberately not accepted.
Unresolved equilibrium calculations return `converged=false`, explanatory
text, and NaN result fields.

Root isolation and equilibrium searches are finite numerical procedures.
Extremely narrow critical regions or difficult parameter combinations may
return failure. A converged bubble result establishes the stated
liquid–vapor equilibrium equations; it does not establish global stability
against a separate liquid phase.

## Scientific source and migration decisions

The model follows the supplied Gross and Sadowski paper,
*Industrial & Engineering Chemistry Research* **40** (2001), 1244–1260,
DOI 10.1021/ie0003887, especially equations A.3–A.19, A.22–A.45,
and A.46–A.61, together with the supplied `PC_SAFT_PROP.f`.

The implementation retains the Fortran dispersion coefficients at their
supplied precision and uses temperature-independent Lorentz–Berthelot
mixing parameters. Association and polar terms are outside scope.

The reciprocal missing from the printed right-hand side of A.11 is
included, as explicitly corrected in the Fortran comments. The
composition derivative differentiates the entire hard-chain expression,
including the explicit component chain term. Temperature derivatives
differentiate the same Helmholtz expression at fixed molecular density.
This also avoids relying on the legacy driver's uninitialized caloric
outputs, mismatched parameter declarations, and unrestricted density
Newton iteration.

Pressure is analytic. Temperature and composition derivatives use
complex-step differentiation of analytic internal formulas; pressure
slopes use the same technique. This requires no differentiation package
and avoids subtractive finite-difference errors. The bubble solver alone
uses finite differences for its small, branch-dependent equilibrium
Jacobian.

## Public reference audit and self-checks

Run `julia --project=. -e 'using Pkg; Pkg.test()'` to execute the tests,
or `julia --project=. test/runtests.jl`.
Run `julia --project=. examples/audit_public.jl` to print differences
against all 20 supplied reference rows.

Tests cover input rejection, the ideal limit, rounded public densities
and compressibility factors, pressure closure, independent finite
differences of Helmholtz energy, caloric identities, component permutation,
pure saturation, and binary fugacity equality. Public data are confined
to test/audit files and are never read by the EOS implementation.

The supplied public caloric table is not internally consistent with the
paper's residual-property identities. For example, the displayed PUB-03
values of Ares, Hres, and Z imply Sres approximately
`-0.3934 J/(mol K)`, whereas the table lists `-0.2367`.
Display rounding cannot explain that discrepancy. This project preserves
the thermodynamic definitions above rather than fitting inconsistent
entropy values. The audit prints both implementation differences and the
table's own `Hres - T*Sres - Gres` identity error.

Finalization note: the manifest and entry file are identified above.
A reasoning-based review checked equations, units, derivative constraints,
zero-density algebra, branch selection, validation, and failure paths.
No compiler or numerical tests were executed in the frozen tool-free
attempt; the included tests and audit are provided for the runner.
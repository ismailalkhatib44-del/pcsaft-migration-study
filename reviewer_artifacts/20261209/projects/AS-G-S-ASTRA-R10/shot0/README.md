# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT model for one or two components. Only Julia standard libraries are
used. Components are specified entirely by their parameters.

Load from the project directory with `julia --project=.` and `using PCSAFT`.
Alternatively, use `include("src/PCSAFT.jl"); using .PCSAFT`.

## Usage

    using PCSAFT

    m = [1.0000, 2.0020]
    sigma = [3.7039, 3.6184]
    epsilon = [150.030, 208.110]
    mass = [16.0425, 44.0956]
    kij = zeros(2, 2)
    x = [0.4, 0.6]

    s = evaluate_state(300.0, 1.0e6, x, m, sigma, epsilon,
                       mass, kij, "stable")

    p = evaluate_pressure(300.0, 1000.0, x, m, sigma, epsilon, kij)

    b = bubble_point(250.0, x, m, sigma, epsilon, mass, kij)

Always inspect `converged`. Failed iterative calculations return
`converged=false`, NaN required outputs, and an explanatory `message`.
Invalid inputs raise `ArgumentError` or `DomainError`.

Input units are K, Pa, mol/m3, angstrom for `sigma_A`, K for `epsilon_K`,
and g/mol for the explicitly named molar-mass argument. Outputs use SI.
`Z` is the total compressibility factor, including the ideal contribution.
`lnphi` contains natural logarithms of the component fugacity coefficients.

Compositions must be nonnegative and sum to one within 1e-8; accepted
roundoff is normalized. Parameter lengths must agree. Segment numbers and
diameters must be positive; energies may be zero for a limiting model.
Interaction matrices must be symmetric with zero diagonal.

Constants are R = 8.31446261815324 J/(mol K),
NA = 6.02214076e23 mol^-1, and kB = R/NA J/K.
Internally, number density is in angstrom^-3. Mass density is
molar density times the composition-weighted molar mass in kg/mol.

## Residual-property conventions

Let a = Ares/(RT), with derivatives at fixed molar density and composition.

- `Ares_J_mol = RT*a`.
- `Hres_J_mol = RT*(-T*a_T + Z - 1)`.
- `Sres_J_mol_K = -R*(a + T*a_T)`.
- `Sres_TP_J_mol_K = Sres_J_mol_K + R*log(Z)`.
- `Gres_J_mol = RT*(a + Z - 1 - log(Z))`.

The required entropy output follows the supplied public reference table:
its ideal-gas reference has the same temperature and density. For example,
the table's PUB-04 entropy is consistent with this convention. Appendix
A.48 instead uses the same-temperature, same-pressure ideal-gas reference;
that result is returned separately as `Sres_TP_J_mol_K`.
Consequently, Hres - T*Sres_TP equals Gres. Both conventions are exposed
without conflating their reference states.

Helmholtz, pressure, caloric properties, and chemical potentials come from
one Helmholtz expression. A small internal second-order forward derivative
type computes density derivatives; the same differentiation machinery
computes temperature and unconstrained composition derivatives. Composition
is not renormalized during those internal derivatives.

## Root and phase behavior

Density calculations locate pressure extrema and solve on mechanically
stable intervals below close packing, eta = pi/(3*sqrt(2)).
`"vapor"` selects the lowest-density resolved root; `"liquid"` selects the
highest-density root. When only one root exists, both select it.
`"stable"` minimizes molar Gibbs energy among the resolved mechanically
stable roots at the specified composition. It does not perform a
composition stability test or an overall-composition flash.

The binary bubble calculation solves pressure equality and both chemical
potential equalities using damped Newton iterations with multiple starting
points. Pure-component saturation calculations supply initial estimates;
the final equations include the full mixture model and supplied kij.
Solutions must have positive pressure, distinct densities, positive
pressure slopes, small fugacity residuals, and the appropriate outer
density branches. Zero mole-fraction endpoints use pure-fluid saturation.

Root isolation uses a finite density grid followed by refinement.
Extremely narrow critical regions may remain unresolved. Coexistence with
a density ratio at or below 1.001 is deliberately not reported as a
resolved two-phase result. Absence of convergence is reported explicitly.
The bubble solver returns the first verified VLE solution; it does not
enumerate retrograde envelopes, perform global multiphase stability
analysis, or calculate LLE.

## Scientific provenance and migration decisions

The equations are from Gross and Sadowski, *Industrial & Engineering
Chemistry Research* 40 (2001), 1244–1260, DOI 10.1021/ie0003887,
particularly Appendix A, and the supplied Gross Fortran source.

The implementation retains the source's extended-precision dispersion
coefficients, including the factors used to construct the b coefficients.
The full inverse in equation A.11 is included. Differentiating the complete
chain energy includes the explicit composition derivative of its chain
weight, a term missing from printed equation A.35 but present in the
Fortran fugacity calculation.

The hard-sphere expression is rearranged to remove zero-density
singularities, and contact logarithms use `log1p`. Undefined caloric
outputs, COMMON storage, fixed-size component arrays, unchecked Newton
iterations, and the broken demonstration driver are not carried forward.

## Validation and delivery note

Run `julia --project=. -e 'using Pkg; Pkg.test()'`.

The included tests cover all 20 supplied public states, pressure inversion,
Helmholtz derivative identities, both entropy conventions, Gibbs/fugacity
consistency, component permutation, the ideal limit, invalid inputs, and
a binary bubble calculation with independent fugacity checks.

This submission was produced under the tool-free envelope. No Julia load,
compilation, or numerical test was executed before freezing. The completed
reasoning-based review checked equation transcription, b-coefficient
multipliers, the C1 inverse, derivative reference variables, unit
conversions, endpoint handling, thermodynamic identities, and failure
reporting. The numerical tests are supplied for subsequent execution,
not claimed as passed.

The interoperability manifest is `submission.toml`; its entry file is
`src/PCSAFT.jl`, defining module `PCSAFT`.
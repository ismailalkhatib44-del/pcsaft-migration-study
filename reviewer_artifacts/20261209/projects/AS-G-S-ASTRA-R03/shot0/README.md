# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT equation for one or two components. Only Julia standard libraries are
used. Parameters are supplied explicitly; there is no compound database or
case-specific calculation logic.

## Loading and use

Requires Julia 1.9 or later. From the project directory:

    julia --project=.

Then:

    using PCSAFT

    x = [0.4, 0.6]
    m = [1.0, 2.0020]
    sigma = [3.7039, 3.6184]
    epsilon = [150.03, 208.11]
    mass = [16.0425, 44.0956]
    kij = zeros(2, 2)

    s = evaluate_state(300.0, 2e6, x, m, sigma, epsilon, mass, kij, "stable")
    s.rho_mol_m3
    s.lnphi
    s.Hres_J_mol

    p = evaluate_pressure(300.0, 1000.0, x, m, sigma, epsilon, kij)
    b = bubble_point(200.0, x, m, sigma, epsilon, mass, kij)
    b.converged

The evaluator can instead include `src/PCSAFT.jl` directly and use the resulting
`PCSAFT` module. Its entry points are declared in `submission.toml`.

Run the supplied checks with:

    julia --project=. test/runtests.jl

## Units and conventions

Inputs use K, Pa, mol/m³, and g/mol for the explicitly named molar-mass argument.
Segment diameter `sigma_A` is in angstrom; `epsilon_K` means epsilon/k in K.
Segment number is dimensionless. Compositions must be nonnegative and sum to
one within 1e-8; accepted rounding error is normalized. Interaction matrices
must be finite, symmetric, and have zero diagonal.

Outputs use mol/m³, kg/m³, J/mol, and J/(mol K). `Z` is the total compressibility
factor, including the ideal contribution. Fugacity coefficients are returned
as `lnphi`; exponentiate them if ordinary coefficients are required.

Constants are R = 8.31446261815324 J/(mol K), exact Avogadro constant
NA = 6.02214076e23 mol⁻¹, and Julia's value of pi. Internally, molecular number
density in angstrom⁻³ is molar density times NA times 1e-30.

`Ares_J_mol` is residual Helmholtz energy relative to an ideal gas at the same
temperature and density. Residual enthalpy, entropy, and Gibbs energy use the
same temperature and pressure as the ideal-gas reference:

- a = Ares/(RT).
- Z = 1 + rho (partial a / partial rho).
- Hres/(RT) = -T (partial a / partial T at fixed rho,x) + Z - 1.
- Sres/R = -T (partial a / partial T at fixed rho,x) - a + log(Z).
- Gres/(RT) = a + Z - 1 - log(Z).

Consequently Gres = Hres - T Sres and Gres/(RT) = sum(x .* lnphi).

## Numerical behavior

Density inversion locates spinodals, brackets pressure roots on mechanically
stable intervals, and uses safeguarded Newton iteration. Vapor and liquid
requests select the lowest and highest stable density roots respectively.
When only one exists, both requests select it. `"stable"` selects the
minimum-Gibbs homogeneous root at the supplied composition; it is not a
mixture flash or a global composition-stability calculation.

The implementation restricts packing fraction to below pi/(3 sqrt(2)).
Fixed-density calculations support zero density and can return negative
pressure in unstable regions. This is an EOS evaluation, not a declaration
of phase stability.

Bubble calculations solve pressure and component chemical-potential equality
with a damped, multistart Newton method. Temperature and liquid composition
are fixed; vapor composition and both densities are unknown. Accepted
solutions must have distinct densities, positive pressure, positive
mechanical slopes, and the selected liquid/vapor density branches. Binary
composition endpoints reduce to pure saturation. A one-component call also
calculates saturation.

Bubble convergence does not establish global stability against additional
liquid phases. Very near criticality, at extremely low saturation pressures,
or outside a vapor-liquid region, the numerical search may fail. Failure
returns `converged=false`, NaN outputs, and a diagnostic message. Invalid
inputs and failed homogeneous density calculations raise clear exceptions.
There are finite iteration limits throughout.

## Scientific implementation and migration decisions

The implementation follows Gross and Sadowski, Industrial & Engineering
Chemistry Research 40 (2001), 1244–1260, especially Appendix A, together with
the supplied Gross Fortran routines.

It retains the full-precision dispersion coefficients and Lorentz–Berthelot
mixing rules from PERTPAR. The complete bracket in equation A.11 is inverted,
as required by the correction recorded in the Fortran source.

Pressure is evaluated analytically. Temperature and composition derivatives
of the common Helmholtz expression use a small internal forward
differentiation scalar. This includes the direct composition derivative of
the chain term, which is absent from the printed A.35 but present in the
supplied Fortran. Density-independent moment ratios and `log1p` avoid
zero-density singular expressions.

The old global COMMON blocks, fixed component storage, interactive driver,
unbounded equilibrium iteration, inconsistent TEST declarations, and
uninitialized caloric output transfer are replaced with explicit arguments,
local state, bounded solvers, and returned properties. No association,
electrostatic, or ideal-gas heat-capacity model is included.

## Validation and delivery note

The included tests cover all 20 supplied public density/Z rows, pressure
round trips, numerical checks of Helmholtz derivatives, Gibbs–Duhem
consistency, caloric identities, component permutation, the exact ideal
limit, the hard-sphere limit, coexistence equations, and invalid inputs.

Some supplied public caloric display values are not mutually consistent
with the paper's thermodynamic definitions. For example, PUB-03's reported
Ares, Hres, and Z imply Sres approximately -0.393 J/(mol K), whereas its table
lists -0.2367. The implementation preserves the Appendix A identities rather
than fitting these inconsistent displayed quantities. Public regression
checks therefore use density and total Z, with separate thermodynamic
checks for caloric properties.

Delivery manifest: `submission.toml`. Entry file: `src/PCSAFT.jl`.
Reasoning-based review checked equation transcription, coefficient
multipliers, units, derivative constraints, ideal limits, phase-root
selection, and failure reporting. Compilation and tests were not executed:
this submission was prepared under the requested tool-free envelope.
# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT equation of state for one or two components. All model inputs are
explicit parameters. Association, explicit polar contributions, compound-name
lookup, and external thermodynamic libraries are absent.

Julia 1.9 or later is supported. Only standard libraries are used.

## Load and run

From the project directory:

    julia --project=.

Then:

    using PCSAFT

    x = [0.5, 0.5]
    m = [2.0020, 3.0576]
    sigma_A = [3.6184, 3.7983]
    epsilon_K = [208.11, 236.77]
    molar_mass_g_mol = [44.0956, 86.1754]
    kij = zeros(2, 2)

    p = evaluate_pressure(350.0, 500.0, x, m, sigma_A, epsilon_K, kij)

    s = evaluate_state(350.0, 1.0e6, x, m, sigma_A, epsilon_K,
                       molar_mass_g_mol, kij, "stable")

    b = bubble_point(350.0, x, m, sigma_A, epsilon_K,
                     molar_mass_g_mol, kij)

Check `converged` before using a result. Fugacity coefficients are returned as
`lnphi`; use `exp.(s.lnphi)` when ordinary coefficients are wanted.

The evaluator can also load the module directly:

    include("src/PCSAFT.jl")
    using .PCSAFT

## Interfaces and units

All component vectors use the same order. Supply one or two positive segment
numbers, positive diameters, positive energy parameters, and a symmetric `kij`
matrix with zero diagonal. The implementation does not impose `m >= 1`;
the supplied paper includes a segment number below one.

Compositions must be finite, nonnegative, and sum to one within 1e-10.
Only rounding-level normalization is performed. Exact zero mole fractions are
supported. Molar masses must be positive and are supplied in g/mol.

- `evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`
  returns `P_Pa`, `Z`, `Ares_J_mol`, and `converged`. Additional fields include
  `dP_drho`, `eta`, and a status message.
- `evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
  molar_mass_g_mol, kij, phase)` returns `rho_mol_m3`, `Z`, `Ares_J_mol`,
  `Hres_J_mol`, `Sres_J_mol_K`, `lnphi`, and `converged`. Additional fields
  include `Sres_TP_J_mol_K`, mass density in kg/m3, residual Gibbs energy in
  J/mol, calculated pressure, packing fraction, and the number of admissible
  roots.
- `bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
  molar_mass_g_mol, kij)` returns `P_Pa`, `y_vapor`,
  `rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`.
  One-component calls and exact binary endpoints calculate pure saturation.

Temperature is in K, pressure in Pa, and molar density in mol/m3.
`sigma_A` is in angstrom and `epsilon_K` is epsilon/k in K.
`Z` includes the ideal-gas contribution of one.

Invalid arguments raise `ArgumentError`, or `DomainError` for a density outside
the packing-fraction domain. Numerical failure returns `converged=false`
and a message; failed state and bubble outputs contain NaNs.

The fixed-density function accepts zero density and returns the exact vacuum
limit. It can evaluate finite negative-pressure and mechanically unstable EOS
points. Its convergence flag indicates successful evaluation, not stability.

## Thermodynamics and entropy convention

Constants:

- R = 8.31446261815324 J/(mol K), as required by the submission contract.
- Avogadro constant = 6.02214076e23 mol^-1.
- Boltzmann constant is consequently R divided by the Avogadro constant.
- Number density in angstrom^-3 is molar density times Avogadro constant times
  1e-30.
- The packing-fraction domain is 0 <= eta < pi/(3 sqrt(2)).

The reduced residual Helmholtz energy is `a = Ares/(R*T)`. With number density
held fixed for temperature differentiation:

    Z = 1 + eta * da/deta
    Ares = R*T*a
    Hres = R*T*(-T*da/dT + Z - 1)
    Sres = R*(-T*da/dT - a)
    Sres_TP = Sres + R*log(Z)
    Gres = R*T*(a + Z - 1 - log(Z))

`Sres_J_mol_K` uses the ideal-gas reference at the same temperature and
density, matching the supplied public entropy values. It is
`-(dAres/dT)` at fixed density and composition. The additional
`Sres_TP_J_mol_K` uses the ideal-gas reference at the same temperature and
pressure, as in equations A.47–A.48.

Helmholtz residual energy also uses the same-temperature, same-density
reference. Residual enthalpy is unchanged by this entropy reference choice
because ideal-gas enthalpy depends only on temperature. Gibbs residual energy
uses the same-temperature, same-pressure reference. Thus:

    Hres = Ares + T*Sres + R*T*(Z - 1)
    Gres = Hres - T*Sres_TP
    Gres = R*T*sum(x .* lnphi)

No ideal-gas heat-capacity model is needed for these residual quantities.

Composition derivatives are evaluated at fixed temperature and number density,
treating mole fractions as independent variables, followed by the projection
in equation A.33. Internal derivative inputs are deliberately not normalized.

The shared Helmholtz kernel and an internal scalar differentiation type provide
first and second density derivatives, temperature derivatives, and composition
derivatives. The nonlinear bubble solver uses numerical derivatives of its
small residual system. No differentiation package is required.

Source basis: Gross and Sadowski, Industrial & Engineering Chemistry Research
40 (2001), 1244–1260, DOI 10.1021/ie0003887, particularly Appendix A; and the
supplied Gross Fortran source.

The implementation retains full-precision Fortran dispersion coefficients.
The Fortran multipliers on the b coefficients are included exactly once.
The right-hand side of A.11 is inverted. Differentiating the chain energy
retains the explicit `-(m_k-1)*log(g_kk)` contribution omitted from printed
A.35. The superscript on the left of A.38 is interpreted as dispersion.
The scalar differentiation implementation avoids zero-times-negative-power
expressions at zero density.

The Fortran driver, COMMON blocks, uninitialized output propagation, and
density-iteration bookkeeping defects are not reproduced.

## Phase selection and numerical scope

Density searches combine logarithmic and linear packing-fraction samples,
pressure-slope extrema, and safeguarded root refinement. The accepted pressure
residual is at most `max(1e-7 Pa, 1e-10*P)`.

`"vapor"` chooses the lowest-density mechanically admissible root and
`"liquid"` the highest. If only one admissible root exists, both requests
return it. `"stable"` selects the homogeneous root with minimum Gibbs energy
at the supplied composition. It does not perform a compositional stability
analysis or a multiphase flash.

Binary bubble calculations solve pressure equality and both chemical-potential
equalities in transformed density and composition variables. Multistart,
damping, and deflation of coincident phases assist convergence. Accepted
solutions are checked against liquid and vapor density branches at their own
compositions and rechecked after common-pressure refinement.

Finite sampling and multistart iteration do not prove that every possible root
or coexistence solution has been found. Difficult near-critical states,
coalesced phases, extreme parameters, or systems without vapor-liquid
coexistence can return numerical failure. The bubble calculation is not a
global liquid-liquid-vapor stability calculation.

## Self-checks and public data

Run the included checks without installing third-party packages:

    julia --project=. test/runtests.jl

They cover scalar differentiation, zero-density behavior, SI conversions,
pressure round trips, both entropy reference conventions, caloric and Gibbs
identities, finite-difference checks, component-order invariance,
zero-composition endpoints, input validation, pure saturation, and binary
fugacity equality.

All 20 supplied public states are included as test-only fixtures. The state
tests check convergence, thermodynamic consistency, and the reported entropy
against the public comparison tolerance. To compare every reported property
directly with the supplied rounded values, run:

    julia --project=. test/reference_report.jl

This prints signed differences for density, Z, Ares, Hres, and Sres. It also
prints the same-temperature, same-density entropy identity discrepancy within
each supplied reference row.

## Repair and delivery record

The disclosed failures identify an entropy reference mismatch. Their magnitude
is explained by the `R*log(Z)` conversion in equation A.47. The required
`Sres_J_mol_K` now returns the same-temperature, same-density residual entropy;
the previous same-temperature, same-pressure quantity remains available as
`Sres_TP_J_mol_K`. The EOS, derivatives, density and bubble solvers, enthalpy,
Gibbs energy, and fugacity calculations are unchanged.

Public identifiers and tables are never used by the runtime model or solvers.

Manifest: `submission.toml`.
Entry file: `src/PCSAFT.jl`.
Module: `PCSAFT`.

The repair was checked algebraically against the supplied equations and public
failure report. Regression checks were updated for the two entropy conventions,
including a fixed-density finite-difference check. No tools, compiler, or test
runner were used during this repair; the repaired tests have not been executed.
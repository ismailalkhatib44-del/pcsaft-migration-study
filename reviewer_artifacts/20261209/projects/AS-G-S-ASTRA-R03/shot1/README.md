# PCSAFT

Self-contained Julia implementation of non-associating Gross–Sadowski
PC-SAFT for one or two components. Only Julia standard libraries are used.
Parameters are explicit; there is no compound database or case-specific
calculation logic.

## Loading and use

Requires Julia 1.9 or later. Start `julia --project=.` from this directory:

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
    s.Sres_J_mol_K
    s.Sres_TP_J_mol_K

    p = evaluate_pressure(300.0, 1000.0, x, m, sigma, epsilon, kij)
    b = bubble_point(200.0, x, m, sigma, epsilon, mass, kij)
    b.converged

Alternatively, include `src/PCSAFT.jl` directly. Entry points are declared
in `submission.toml`. Run the included tests with:

    julia --project=. test/runtests.jl

## Units and reference conventions

Inputs use K, Pa, mol/m³, and g/mol for the explicitly named molar-mass
argument. `sigma_A` is in angstrom and `epsilon_K` is epsilon/k in K.
Segment number is dimensionless. Compositions must be nonnegative and sum
to one within 1e-8; accepted rounding error is normalized. Interaction
matrices must be finite, symmetric, and have zero diagonal.

Outputs use mol/m³, kg/m³, J/mol, and J/(mol K). `Z` includes the ideal
contribution. Fugacity coefficients are returned as `lnphi`.

Constants are R = 8.31446261815324 J/(mol K), exact Avogadro constant
NA = 6.02214076e23 mol⁻¹, and Julia's pi. Internally, number density in
angstrom⁻³ is molar density times NA times 1e-30.

Let a = Ares/(RT), with a_T evaluated at fixed molar density and composition:

- `Ares_J_mol` = RT a, relative to an ideal gas at the same T and density.
- Z = 1 + rho (partial a / partial rho).
- `Hres_J_mol` = RT (-T a_T + Z - 1).
- `Sres_J_mol_K` = R (-T a_T - a), relative to the same-T,density ideal gas.
- `Sres_TP_J_mol_K` = `Sres_J_mol_K` + R log(Z), relative to the same-T,P ideal gas.
- `Gres_J_mol` = RT (a + Z - 1 - log(Z)), using the same-T,P reference.

Thus Gres = Hres - T Sres_TP and Gres/(RT) = sum(x .* lnphi).
For the required same-density entropy field,
Hres - T Sres = Ares + RT (Z - 1).

## Bounded repair

The disclosed entropy discrepancies are accounted for by the reference-state
conversion R log(Z). The prior artifact returned the same-T,P entropy in
`Sres_J_mol_K`; the public table uses the same-T,density entropy. Equation
A.47 explicitly relates these two quantities. The required field now returns
the same-density entropy, and the original pressure-reference entropy is
available as `Sres_TP_J_mol_K`.

This correction applies to every state through its calculated Z and
Helmholtz derivative. The EOS, coefficients, pressure, density inversion,
enthalpy, fugacity, Gibbs energy, and bubble algorithms are unchanged.
Tests now check all 20 public entropy values and both reference conventions.

## Numerical behavior

Density inversion locates spinodals, brackets pressure roots on mechanically
stable intervals, and uses safeguarded Newton iteration. Vapor and liquid
requests select the lowest and highest stable density roots. When only one
exists, both requests select it. `"stable"` chooses the minimum-Gibbs
homogeneous root at the supplied composition; it is not a mixture flash or
a global composition-stability calculation.

Packing fraction is restricted to below pi/(3 sqrt(2)). Fixed-density
calculations support zero density and may return negative pressure in
unstable regions.

Bubble calculations solve pressure and component chemical-potential equality
using damped multistart Newton iteration. Accepted solutions require distinct
densities, positive pressure, positive mechanical slopes, and the selected
liquid/vapor density branches. Binary endpoints reduce to pure saturation;
single-component calls also calculate saturation.

Bubble convergence does not establish global stability against additional
liquid phases. Near criticality, at extremely low saturation pressure, or
outside a vapor-liquid region, the numerical search may fail. Failure
returns `converged=false`, NaN outputs, and a diagnostic message. Invalid
inputs and failed homogeneous density calculations raise clear exceptions.
All iterations have finite limits.

## Scientific implementation

The implementation follows Gross and Sadowski, Industrial & Engineering
Chemistry Research 40 (2001), 1244–1260, Appendix A, and the supplied Gross
Fortran routines. Full-precision PERTPAR coefficients and Lorentz–Berthelot
mixing rules are retained. The full bracket in A.11 is inverted, as specified
by the Fortran correction.

Pressure is analytic. Temperature and composition derivatives use an
internal forward differentiation scalar applied to the common Helmholtz
expression. This includes the direct composition derivative of the chain
term, absent from printed A.35 but present in the supplied Fortran.
Density-independent moment ratios and `log1p` avoid zero-density singularities.

Explicit arguments and returned properties replace COMMON blocks, fixed
storage, the interactive driver, inconsistent TEST declarations, and
uninitialized caloric output transfer. Association, polar terms, and
ideal-gas heat capacities are outside scope.

## Validation and delivery

Tests include all 20 public density, Z, and entropy rows, pressure round
trips, Helmholtz derivatives, both entropy reference identities,
Gibbs–Duhem consistency, component permutation, ideal and hard-sphere
limits, coexistence equations, and invalid inputs.

Manifest: `submission.toml`. Entry file: `src/PCSAFT.jl`.
The repair was reviewed algebraically against A.47–A.50 and the disclosed
entropy differences. Compilation and tests were not executed under the
tool-free delivery envelope.
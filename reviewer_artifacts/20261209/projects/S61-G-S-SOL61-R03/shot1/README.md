# GrossPCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one
or two explicit components. No external dependencies or thermodynamic
implementations are used. Julia 1.9 or newer is supported.

Launch Julia with `julia --project=.` and enter:

    using GrossPCSAFT
    m = [1.2414, 1.0000]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.030; 0.030 0.0]
    x = [0.4, 0.6]
    s = evaluate_state(300.0, 5e6, x, m, sigma, epsilon, mass, kij, "stable")
    q = evaluate_pressure(300.0, s.rho_mol_m3, x, m, sigma, epsilon, kij)

For a binary bubble point:

    m = [2.0020, 3.0576]
    sigma = [3.6184, 3.7983]
    epsilon = [208.110, 236.770]
    mass = [44.0956, 86.1754]
    b = bubble_point(300.0, [0.4, 0.6], m, sigma, epsilon, mass, zeros(2, 2))

All public functions return named tuples and follow the argument order
in the supplied contract. The discovery manifest is `submission.toml`;
its entry file is `src/GrossPCSAFT.jl`, module `GrossPCSAFT`.

## Units and thermodynamic conventions

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K).
Segment diameters are supplied in angstrom and molar masses in g/mol.
`epsilon_K` means epsilon divided by Boltzmann's constant.

R = 8.31446261815324 J/(mol K); Avogadro's constant =
6.02214076e23 mol⁻¹. Internally, number density is in
molecules/angstrom³, with rho_A = rho_mol_m3 * Avogadro * 1e-30.
`Z` includes the ideal contribution of one; the public table displays Z-1.

The disclosed entropy failures identify a reference-state mismatch:
the previous entropy differs from the supplied observations by
R log(Z), within their rounding. Gross and Sadowski A.47 explicitly
distinguishes entropy departures at the same T,density and at the
same T,P. The required `Sres_J_mol_K` now reports the same-T,density
departure matching the supplied observations. The same-T,P departure
remains available as `Sres_TP_J_mol_K`.

With a = Ares/(RT) and aT = (da/dT)_rho,x:

- Ares_J_mol = RT a.
- Hres_J_mol = RT[-T aT + Z - 1].
- Sres_J_mol_K = R[-T aT - a] = -(dAres/dT)_rho,x.
- Sres_TP_J_mol_K = Sres_J_mol_K + R log(Z).
- Gres_J_mol = RT[a + Z - 1 - log(Z)].

Enthalpy and Gibbs departures use the ideal gas at the same T,P.
Consequently, Gres = Hres - T*Sres_TP, and
Gres = RT sum(x .* lnphi). The entropy repair preserves the EOS,
temperature derivative, enthalpy, Gibbs energy, fugacity, density,
and bubble algorithms.

`lnphi` contains natural logarithms of fugacity coefficients, including
infinite-dilution coefficients at zero mole fraction. Coefficients
can be obtained with `exp.(s.lnphi)`.

## Validation and solving behavior

Compositions must be finite, nonnegative, and sum to one within 1e-8;
only this small discrepancy is normalized. All pure parameters and
molar masses must be finite and positive. Segment numbers below one
are supported. `kij` must be finite, symmetric, and have a zero diagonal.
Inputs are copied and never modified.

Density solving partitions pressure into mechanically stable intervals
using pressure extrema, then applies safeguarded Newton/bisection.
The density domain ends just below pi/(3 sqrt(2)) in packing fraction.
`"vapor"` selects the lowest-density mechanical root; `"liquid"` selects
the highest; `"stable"` selects the root with minimum Gibbs energy
at the specified composition. This is homogeneous branch selection,
without a global mixture stability analysis.

Fixed-density evaluation supports mechanically unstable states and
returns `mechanically_stable`. Zero density returns P=0, Z=1, Ares=0.
Densities beyond the packing domain raise `DomainError`.

The bubble solver enforces component fugacity equality using log
pressure and normalized vapor composition. Damped Newton iteration
uses pressure continuation as a fallback. Convergence requires distinct
liquid and vapor densities and logarithmic fugacity residuals below
2e-8. Pure fluids and binary endpoints are also supported.

Invalid inputs raise `ArgumentError` or `DomainError`. Failed homogeneous
density solves raise `ConvergenceError`. Failed bubble calculations
return `converged=false`, NaN required outputs, and a reason. Difficult
critical or extreme-parameter calculations can fail explicitly because
iteration counts and density scanning resolution are finite.

Association, polar terms, solid phases, global phase stability, and
liquid-liquid equilibrium solving are outside scope.

## Scientific basis and self-checks

The implementation follows the supplied Gross and Sadowski (2001)
Appendix A and retains the full dispersion-coefficient precision from
Fortran PERTPAR. It applies the reciprocal correction to A.11.
Derivatives propagate through the same Helmholtz expression, including
the explicit composition derivative of the chain term and the
temperature dependence of segment diameters. Factoring the hard-sphere
expression removes zero-density divisions.

Run the supplied checks with:

    julia --project=. test/runtests.jl

Checks cover the 20 supplied public states, pressure inversion,
thermodynamic derivatives, both entropy conventions, ideal limits,
phase selection, pure saturation, binary fugacity equality, and invalid
inputs. Public comparisons allow for rounded observations and the
specified SI constants.

Finalization: `submission.toml` is the manifest and
`src/GrossPCSAFT.jl` is the entry file. The disclosed entropy differences
and Appendix A.47 were reviewed analytically. Self-checks were updated
to verify entropy against the fixed-density Helmholtz derivative and
to use the same-T,P entropy in the Gibbs identity. No compilation or
tests were executed during this tool-free repair.
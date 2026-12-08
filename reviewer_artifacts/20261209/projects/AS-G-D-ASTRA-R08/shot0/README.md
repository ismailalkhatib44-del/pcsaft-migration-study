# PCSAFT

Self-contained Julia implementation of the non-associating PC-SAFT equation
of Gross and Sadowski (2001), for one or two components. Inputs are explicit
component parameters. Association and explicit polar interactions are outside
scope. Only Julia standard libraries are used.

The evaluator manifest is `submission.toml`. Its entry file is
`src/PCSAFT.jl`, module `PCSAFT`.

## Loading and usage

With Julia 1.9 or later, from the project directory:

    julia --project=. examples/basic.jl

Alternatively, load the entry file directly:

    include("src/PCSAFT.jl")
    using .PCSAFT

The following parameter vectors describe methane and propane:

    m = [1.0000, 2.0020]
    sigma = [3.7039, 3.6184]
    epsilon = [150.030, 208.110]
    mass = [16.0425, 44.0956]
    kij = zeros(2, 2)
    x = [0.4, 0.6]

Fixed-density pressure:

    p = evaluate_pressure(300.0, 100.0, x, m, sigma, epsilon, kij)

Homogeneous state:

    s = evaluate_state(300.0, 1e6, x, m, sigma, epsilon, mass, kij, "vapor")

Isothermal bubble point:

    b = bubble_point(300.0, [0.5, 0.5],
        [2.0020, 3.0576], [3.6184, 3.7983], [208.110, 236.770],
        [44.0956, 86.1754], zeros(2, 2))

Check `b.converged` before using bubble results. On failure, its required
numeric fields contain NaN and `message` describes the failure.

## Inputs and outputs

Inputs use K, Pa, and mol/m3. Segment diameter `sigma_A` is in angstrom;
`epsilon_K` denotes epsilon divided by Boltzmann's constant, in K.
Molar masses are in g/mol, as required by the interface.

All component vectors have the same ordering. Compositions must be
nonnegative and sum to one. Sums within 1e-8 of one are normalized to remove
roundoff. Internal composition derivatives are never normalized.

Segment numbers, diameters, and molar masses must be positive. Segment
energies must be nonnegative; zero permits a hard-chain limiting calculation.
Finite symmetric interaction matrices with zero diagonal are accepted.
No compound-name or public-case lookup occurs in the EOS.

`evaluate_pressure` returns:

- `P_Pa`, `Z`, `Ares_J_mol`, and `converged`;
- additional `eta` and `mechanically_stable` fields.

Zero density returns the ideal-gas limit. A valid fixed-density evaluation
may return negative pressure or mechanical instability; these describe the
mathematical EOS at that density and are not claimed as equilibrium states.

`evaluate_state` returns:

- `rho_mol_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`;
- `lnphi` in component order and `converged`;
- additional Gibbs energy, mass density, packing fraction, calculated
  pressure, target pressure, and phase fields.

The required positive input pressure is solved within the physical packing
domain. `"vapor"` selects the lowest-density mechanically stable root,
`"liquid"` the highest, and `"stable"` the root with minimum molar Gibbs
energy at the supplied composition. When only one stable root exists, all
three choices select it. This is homogeneous root selection, not a mixture
flash or a proof of stability against changes in composition.

`bubble_point` returns:

- `P_Pa` and normalized `y_vapor`;
- `rho_liquid_mol_m3` and `rho_vapor_mol_m3`;
- `converged`, with residual information on success.

One-component inputs and exactly pure endpoints of binary compositions use
pure-fluid saturation. Interior binary compositions use a multistart
coexistence solve. The liquid and vapor must have distinct states, positive
pressure, positive mechanical slopes, and matching pressure and component
fugacities. Their density roots are checked against the liquid and vapor
branches. A sampled tangent-plane check rejects readily detectable
competing phases; it is not an exhaustive global stability proof.

Invalid inputs throw `ArgumentError`. A failed homogeneous calculation
throws a clear numerical error. A failed bubble calculation returns
`converged=false`.

## Scientific conventions

The implementation uses:

- R = 8.31446261815324 J/(mol K);
- Avogadro's constant = 6.02214076e23 mol^-1;
- Boltzmann's constant implicitly equal to R divided by Avogadro's constant;
- 1 angstrom = 1e-10 m.

The internal molecular number density is in angstrom^-3.
Packing fraction is eta = (pi/6) rho_number sum(x_i m_i d_i^3).
It is restricted below pi/(3 sqrt(2)), with a small numerical margin.

A shared reduced residual Helmholtz function a = Ares/(RT) determines
pressure, fugacity, and caloric properties. Derivative arithmetic propagates
first and second derivatives using exact chain rules up to floating-point
roundoff. No external differentiation package is needed.

At fixed temperature and composition:

    Z = 1 + rho * da/drho

Temperature derivatives hold molecular density fixed:

    Hres = R*T*(-T*da/dT + Z - 1)
    Sres = R*(-T*da/dT - a + log(Z))
    Gres = R*T*(a + Z - 1 - log(Z))

Helmholtz energy is residual relative to the ideal gas at the same
temperature and density. Enthalpy, entropy, Gibbs energy, and fugacity use
the paper's conventions, including the entropy correction for the ideal
gas at the same temperature and pressure.

Independent composition derivatives at fixed temperature and density give:

    lnphi_i = a + Z - 1 - log(Z) + da/dx_i - sum(x_j*da/dx_j)

Absent components are allowed in homogeneous calculations, including their
limiting fugacity coefficients.

## Source reconciliation

The equations and coefficients derive from the supplied
`PC_SAFT_PROP.f` and Gross and Sadowski, Industrial & Engineering Chemistry
Research 40 (2001), 1244-1260, DOI 10.1021/ie0003887.

The implementation retains the full-precision Fortran coefficients.
The explicit multipliers on the Fortran `bp` rows are applied exactly once.

The reciprocal missing from the printed right-hand side of A.11 is
included, as documented in the source. The hard-sphere contact expression
uses Appendix A.7, including the squared denominator in its middle term.
Differentiating the complete chain Helmholtz expression includes the direct
chain-prefactor composition derivative omitted from printed A.35.
Derivatives follow the underlying Helmholtz function, avoiding reliance on
mislabelled or inconsistent printed derivative expressions.

COMMON blocks, implicit typing, stale final density quantities,
uninitialized caloric outputs, and the standalone driver's early TEST
diversion are not retained. The original `parame.inp` contents were not
supplied; examples instead use explicit parameters from the supplied
parameter table.

## Numerical methods and limits

Pressure derivatives identify mechanically stable intervals. The isotherm
search combines logarithmic and linear density samples and refines local
derivative minima to resolve narrow unstable intervals. Density roots use
bracketed Newton iterations.

The bubble solver uses logarithmic packing fractions and vapor composition
odds, damped Newton/regularized least-squares steps, and multiple seeds.
Finite differences are used only for the small nonlinear-solver Jacobian;
thermodynamic derivatives come from derivative arithmetic.

Calculations use Float64. Searches and iteration counts are bounded.
Unresolved critical points, nearly coincident phases, pressures below the
resolution of dense-phase pressure cancellation, extreme parameters, or
failure to find a bubble root are reported as unsuccessful calculations.
A finite search cannot guarantee discovery of every root for every
possible parameter set. The bubble solver returns the first verified
solution found by its deterministic multistart ordering.

## Self-checks and public material

Run the included tests:

    julia --project=. -e 'using Pkg; Pkg.test()'

The tests cover derivative arithmetic, dilute and zero-density limits,
invalid inputs, pressure/Helmholtz consistency, fixed-density temperature
and composition derivatives, Gibbs/fugacity identities, component
permutation, pure-component limits, pressure round trips, pure saturation,
and binary bubble fugacity equality.

Compare all 20 supplied public rows:

    julia --project=. examples/public_check.jl

The script reports differences without changing the model or asserting
that every public column is thermodynamically consistent. Its fixture
converts the supplied Celsius/bar inputs to K/Pa and uses the supplied
derived Z column. The public website's displayed compressibility field
was Z-1.

The public caloric columns do not consistently satisfy

    Hres - T*Sres = Ares + R*T*(Z - 1 - log(Z)).

For PUB-03, the two sides are approximately -93.17 and -46.44 J/mol.
The comparison script reports this identity discrepancy for every row.
Reference rows are validation data only.

Final review was reasoning-based and used only the assigned packet.
No tools, compilation, or numerical tests were run before freezing this
submission. The manifest, entry file, and executable self-checks are
included; successful execution is not claimed.
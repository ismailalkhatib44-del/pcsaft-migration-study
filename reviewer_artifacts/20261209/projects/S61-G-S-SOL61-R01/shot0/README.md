# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT equation of state for one or two explicitly parameterized components.
Requires Julia 1.8 or later and has no external dependencies.

The discovery manifest is `submission.toml`; its entry file is
`src/PCSAFT.jl`, defining module `PCSAFT`.

## Usage

Start Julia in the project directory with `julia --project=.`.

    using PCSAFT

    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.5, 0.5]

    state = evaluate_state(
        298.15, 8.0e6, x, m, sigma, epsilon, mass, kij, "stable")

    pressure = evaluate_pressure(
        298.15, state.rho_mol_m3, x, m, sigma, epsilon, kij)

    # A subcritical propane/hexane mixture:
    bubble = bubble_point(
        350.0, [0.4, 0.6],
        [2.0020, 3.0576], [3.6184, 3.7983], [208.11, 236.77],
        [44.0956, 86.1754], zeros(2, 2))

Always inspect `converged`. Numerical failure returns `converged=false`
with a message and unavailable properties represented by `NaN`.
Invalid inputs raise an explanatory error.

`lnphi` contains natural logarithms of fugacity coefficients. Obtain
coefficients, where representable, with `exp.(state.lnphi)`.
The logarithms avoid overflow during equilibrium calculations.

## Inputs and units

The interfaces follow the frozen contract in component order:

- Temperature: K; pressure: Pa.
- Density: mol/m³; returned mass density: kg/m³.
- Segment number `m`: positive and dimensionless, including values below one.
- `sigma_A`: positive segment diameter in angstrom.
- `epsilon_K`: positive energy parameter epsilon/k in K.
- Molar mass: positive g/mol, as specified by the input contract.
- Composition: finite nonnegative mole fractions summing to one.
- `kij`: finite symmetric matrix with zero diagonal.

Composition sums within 1e-8 of one are normalized to remove rounding error.
Symmetry and diagonal roundoff up to 1e-12 are accepted. Inputs are copied;
there is no shared mutable calculation state or component-name database.

Constants are R = 8.31446261815324 J/(mol K), Avogadro's constant =
6.02214076e23 mol⁻¹, and k = R/Avogadro's constant. Internally, molecular
number density is in angstrom⁻³ and one angstrom³ is 1e-30 m³.

`evaluate_pressure` accepts zero density and returns P=0, Z=1, Ares=0.
Its predicted pressure may be negative on an EOS isotherm. Packing fractions
at or above pi/(3 sqrt(2)) are rejected. A pressure-specified calculation
that has no admissible root reports failure.

## Thermodynamic conventions

`Z` is the full compressibility factor, including the ideal contribution.
The public reference's displayed compressibility field is Z−1.

Let a = Ares/(RT), with a_T differentiated at fixed molecular density and
composition. The implementation returns:

- `Ares_J_mol = RT a`.
- `Hres_J_mol = RT[-T a_T + Z−1]`.
- `Sres_J_mol_K = −R[T a_T + a]`.
- `Sres_TP_J_mol_K = Sres_J_mol_K + R ln(Z)`.
- `Gres_J_mol = RT[a + Z−1 − ln(Z)]`.

The required `Sres_J_mol_K` uses the ideal-gas reference at the same
temperature and volume/density. This convention matches the supplied
public entropy rows. Their values satisfy
Hres − T Sres ≈ Ares + RT(Z−1), subject to displayed rounding.

The additional `Sres_TP_J_mol_K` uses the ideal-gas reference at the same
temperature and pressure, as in Appendix A.48. It satisfies
Gres = Hres − T Sres_TP. Both entropies have units J/(mol K).

Composition derivatives are taken without imposing a sum constraint inside
the Helmholtz derivative. The chemical-potential projection then gives
ln(phi_i) = a + Z−1 + a_xi − sum(x_j a_xj) − ln(Z).

## Equations and numerical methods

The implementation follows Gross and Sadowski, Industrial & Engineering
Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887, using the
supplied paper pages and Fortran source.

Hard-sphere, chain, and dispersion contributions share one Helmholtz
expression. The effective diameter is sigma[1−0.12 exp(−3 epsilon_K/T)].
Unlike segments use arithmetic diameter and geometric energy combining
rules with the supplied interaction correction.

The dispersion constants retain the precision of the supplied Fortran
implementation. C1 includes the inverse identified in its correction to
equation A.11. The hard-sphere expression is rearranged into moment ratios
to eliminate density divisions; contact logarithms use `log1p` for the
dilute limit.

An internal second-order forward differentiation type supplies density,
temperature, and unconstrained composition derivatives. Temperature
derivatives hold molecular density fixed, including all effective-diameter
and contact-function dependence. Caloric outputs are calculated explicitly;
the unassigned legacy COMMON outputs and entropy unit error are not carried
into this implementation.

Density calculations isolate spinodals and solve pressure on the intervening
monotonic intervals using safeguarded Newton steps. Local derivative extrema
are refined to help resolve closely spaced spinodals near critical points.
Only roots with positive pressure derivative are selected:

- `"vapor"` selects the lowest density root.
- `"liquid"` selects the highest density root.
- `"stable"` selects the minimum homogeneous molar Gibbs energy.

When one root exists, vapor and liquid selectors both return it. Stable
selection compares homogeneous roots at the specified composition; it does
not perform a global mixture stability or flash calculation.

Binary bubble points solve both logarithmic fugacity equalities in log
pressure and vapor logit coordinates. The method uses numerical derivatives
of the equilibrium residual, damped Newton steps, successive-substitution
fallback, and multiple starting points. Pure saturation and, when needed,
critical properties are computed from this EOS to initialize the solve.
Wilson estimates are initialization only. Coincident liquid/vapor solutions
are rejected. Composition endpoints use pure saturation.

A bubble failure means that the bounded calculation did not find a distinct
liquid/vapor solution. Association, polar terms, global stability analysis,
and liquid-liquid equilibrium searches are outside this project's scope.

## Self-checks and delivery note

Run the supplied tests with:

    julia --project=. -e 'using Pkg; Pkg.test()'

`test/runtests.jl` includes all 20 rounded public reference states,
pressure reconstruction, Gibbs/fugacity and entropy identities, independent
finite-difference thermodynamic derivative checks, ideal-gas limits,
component permutation, zero-fraction reduction, input rejection, and binary
bubble fugacity equality.

This frozen delivery was reviewed by reasoning against the supplied source,
paper equations, public rows, unit conversions, derivative rules, and
convergence paths. In particular, that review identified the public
fixed-volume entropy convention and the A.11 inverse correction. No shell,
compiler, filesystem, browser, or test tools were used; the supplied tests
have not been executed.
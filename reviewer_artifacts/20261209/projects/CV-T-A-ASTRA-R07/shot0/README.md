# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT with explicit component parameters. Only Julia Base is needed for calculations; the tests use the Test standard library. Julia 1.9 or later is supported.

The interoperability manifest is `submission.toml`; its entry file is `src/TitanPCSAFT.jl`, defining module `TitanPCSAFT`.

## Usage

Start Julia with `julia --project=.` and enter:

    using TitanPCSAFT
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.2, 0.8]

    s = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, mass, kij, "liquid")
    p = evaluate_pressure(90.0, s.rho_mol_m3, x, m, sigma, epsilon, kij)
    b = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

Run the demonstration with `julia --project=. examples/demo.jl`. Run the supplied tests with `julia --project=. test/runtests.jl`.

## Inputs and outputs

Temperatures are K; pressures are Pa; densities are mol/m3. Segment diameters are explicitly supplied in angstrom, segment energies as epsilon/k in K, and molar masses in g/mol as required by the interface. Energies are J/mol and entropies J/(mol K). The optional mass-density output is kg/m3.

All component vectors share an ordering. Mole fractions must be nonnegative and sum to one within 1e-10; only normalization roundoff is removed. Parameters and molar masses must be finite and positive. Interaction matrices must be finite, symmetric, and have zero diagonals. The supplied interaction parameters are held constant during temperature differentiation.

`evaluate_state` returns density, total `Z`, residual Helmholtz energy, residual enthalpy, entropy, natural logarithms of fugacity coefficients, and convergence diagnostics. Obtain fugacity coefficients with `exp.(s.lnphi)`.

The required `Sres_J_mol_K` follows the supplied public numerical table: the ideal-gas reference has the same temperature and density. The additional `Sres_PT_J_mol_K` uses the same temperature and pressure, as in Gross and Sadowski equation A.48. Specifically, with a = Ares/(RT):

    Ares = R*T*a
    Hres = R*T*(Z - 1 - T*(da/dT)rho,x)
    Sres(T,rho) = -R*(a + T*(da/dT)rho,x)
    Sres(T,P) = Sres(T,rho) + R*log(Z)

`evaluate_pressure` returns pressure, total Z, and residual Helmholtz energy. Zero density is supported through the analytic limit. Fixed-density evaluations can return negative pressures on stretched or unstable homogeneous branches.

`bubble_point` requires two components and returns bubble pressure, normalized vapor composition, and distinct liquid/vapor molar densities. Binary composition endpoints are treated as pure-fluid saturation. Check `converged` before consuming results.

## Scientific implementation

The equations follow Gross and Sadowski, *Industrial & Engineering Chemistry Research* 40 (2001), 1244–1260, DOI 10.1021/ie0003887, principally Appendix A and Table 1. The supplied Cordier Titan implementation and 2021 alkanofer paper establish the migration context and example parameter choices.

The Helmholtz energy contains hard-chain and dispersion contributions. Arithmetic diameter mixing and geometric energy mixing with the factor `(1-kij)` are used. There are no association or polar contributions.

Pressure uses the analytical density derivative represented by equations A.25–A.31. Temperature and unconstrained composition derivatives use complex-step differentiation of the Helmholtz expression. Composition derivatives hold molecular density fixed and include differentiation of the explicit chain-composition prefactor, including the term omitted from the printed equation A.35 but present in the supplied Fortran correction.

Moment-ratio algebra and `log1p` remove removable zero-density singularities and reduce cancellation. Universal coefficients retain the precision supplied in Table 1. Constants are:

- R = 8.31446261815324 J/(mol K), as specified.
- Avogadro constant = 6.02214076e23 mol^-1.
- One angstrom cubed = 1e-30 m3.
- The implied Boltzmann constant is R divided by the Avogadro constant.

These replace the legacy rounded and slightly inconsistent constants.

## Numerical behavior and scope

Density inversion scans for stationary pressures, refines narrow local pressure loops, and brackets roots on mechanically stable intervals. `"vapor"` chooses the lowest-density root; `"liquid"` chooses the highest. When only one root exists, both choices return it. `"stable"` minimizes homogeneous molar Gibbs energy among the available mechanically stable roots. This is a homogeneous branch selection, not a multicomponent global phase-stability or flash calculation.

Bubble calculations solve both logarithmic fugacity equalities in log pressure and vapor-composition log odds. Damped Newton steps, a successive-substitution fallback, and bounded restarts are used. Identical-phase solutions are rejected. Pure endpoints use bracketed equality of liquid and vapor Gibbs energy.

Calculations are bounded to packing fractions below pi/(3sqrt(2)), following the supplied paper. Root searches and bubble iterations are finite numerical searches rather than proofs that every possible phase branch has been found. Extremely near-critical, highly asymmetric, or otherwise difficult states may fail explicitly. Bubble nonconvergence returns `converged=false`; invalid inputs and unsuccessful homogeneous density inversions raise clear errors.

Inputs are copied, with no mutable global state, database access, external execution, or dependence on compound names. The one- and two-component contract is supported; the homogeneous equations also accept longer component vectors. Legacy console formatting, database parsers, incomplete association routines, empirical ideal heat-capacity adjustments, and solid-property tables are outside this implementation's scope.

## Review and validation status

The frozen tool-free attempt permitted no compilation or execution. No runtime test success is claimed.

Reasoning-based self-review covered coefficient transcription, angstrom-to-SI conversion, pressure/Helmholtz consistency, fixed-density temperature differentiation, unconstrained composition differentiation, entropy-reference conventions, phase-root selection, and exclusion of trivial bubble solutions.

The unexecuted test suite includes all 20 supplied density/caloric states, six fugacity examples, nine bubble examples, independent finite-difference thermodynamic identities, extensive chemical-potential derivatives, component-order invariance, dilute limits, phase separation, pressure round trips, and invalid-input rejection. Reference values occur only in tests and do not influence calculations.
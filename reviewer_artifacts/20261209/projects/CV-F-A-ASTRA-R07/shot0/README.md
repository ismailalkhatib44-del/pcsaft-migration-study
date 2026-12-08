# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT equation for one or two components. It uses explicit parameters and
Julia Base; the test suite additionally uses the standard-library Test module.
Julia 1.9 or later is supported.

The implementation follows Gross and Sadowski, Industrial & Engineering
Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887, especially
Table 1 and Appendix A. Association, polar terms, and temperature-dependent
binary interaction parameters are outside scope.

## Use

Start Julia with this directory as its project:

    julia --project=.

Then:

    using PCSAFT
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    masses = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    s = evaluate_state(298.15, 2e6, [0.5, 0.5],
                       m, sigma, epsilon, masses, kij, "stable")
    s.converged
    s.rho_mol_m3
    exp.(s.lnphi)

    p = evaluate_pressure(298.15, s.rho_mol_m3, [0.5, 0.5],
                          m, sigma, epsilon, kij)

    b = bubble_point(110.0, [0.5, 0.5],
                     m, sigma, epsilon, masses, kij)
    b.converged
    b.P_Pa
    b.y_vapor

Alternatively, include src/PCSAFT.jl and use .PCSAFT.

## Units and conventions

Inputs use K, Pa, mol/m3, segment count m, sigma in angstrom, epsilon/k in K,
and molar masses in g/mol. Outputs use mol/m3, kg/m3, J/mol, and J/(mol K).
Compositions must be nonnegative and sum to one within 1e-8; rounding within
that tolerance is normalized. Parameters must be finite and positive.
The finite kij matrix must be symmetric with zero diagonal.

Constants are R = 8.31446261815324 J/(mol K) and
NA = 6.02214076e23 mol^-1. Consequently kB = R/NA. Number density inside the
EOS is molar density multiplied by NA*1e-30, in molecules per cubic angstrom.
The supported packing fraction is below pi/(3*sqrt(2)).

Z is the total compressibility factor, not Z-1.

Ares is the residual Helmholtz energy relative to an ideal gas at the same
temperature and molar density. Hres is the residual enthalpy.

The supplied public entropy values use the ideal gas at the same temperature
and density. Accordingly, the required Sres_J_mol_K field is

    Sres(T,rho) = -R*(a + T*da/dT)

where a = Ares/(R*T), with the derivative at fixed molar density and composition.
For the temperature-and-pressure convention of paper Eq. A.48, use the
additional Sres_TP_J_mol_K field:

    Sres(T,P) = Sres(T,rho) + R*log(Z)

Gres_J_mol uses the temperature-and-pressure reference and satisfies both
Gres = Hres - T*Sres_TP and Gres/(R*T) = sum(x .* lnphi).
Ures_J_mol and rho_mass_kg_m3 are also returned.

## Numerical methods

The Helmholtz expression is evaluated using density-independent moment ratios,
avoiding removable singularities at zero density. Pressure uses the analytic
hard-chain and dispersion derivatives. Temperature and unconstrained
composition derivatives use complex-step differentiation of the complete
Helmholtz expression. This includes the explicit derivative of the chain
weight in Eq. A.4; directly copying the printed Eq. A.35 would omit that term.
The dispersion derivative is taken from A.10, avoiding the superscript typo
on the left side of printed Eq. A.38.

Density calculations find stationary pressures, partition the isotherm into
mechanically stable branches, and solve pressure with safeguarded Newton
iterations. Sampled derivative extrema are refined to help resolve narrow
near-critical loops.

For homogeneous states, "vapor" selects the lowest available stable density
root and "liquid" the highest. With only one root these return the same state.
"stable" selects the lowest molar Gibbs energy among the homogeneous roots at
the requested composition. This is not a global mixture phase-stability
analysis or a flash calculation.

Bubble calculations solve the two component fugacity equalities in log pressure
and vapor-composition log ratio. Every trial solves pressure on the outer
stable liquid and vapor branches. Damped Newton iterations, fugacity
substitution, and parameter-derived starting estimates are used. Equal-density
single-phase solutions are rejected. Pure composition endpoints use a
bracketed saturation calculation.

A bubble result is accepted only with normalized positive vapor composition
for interior compositions, positive distinct phase densities, pressure closure,
and maximum absolute log-fugacity mismatch below 2e-9. Composition endpoints
retain their exact zero entry.

Invalid inputs throw an ArgumentError. Unresolved states and bubble points
return converged=false with NaN property fields and a message. A numerical
domain failure can instead raise a descriptive error. Fixed-density pressure
calculations may return negative pressure or a mechanically unstable state:
they evaluate the EOS at the supplied density without imposing phase stability.

The finite branch search and multistart bubble search cannot guarantee discovery
of every solution for arbitrary pathological parameters or extremely close
critical states. No liquid-liquid equilibrium or global tangent-plane stability
test is implemented. Check converged before using calculated properties.

## Checks and submission

Run the supplied checks with:

    julia --project=. -e "using Pkg; Pkg.test()"

Tests cover all 20 supplied homogeneous reference rows, six fugacity references,
nine bubble references, pressure closure, Helmholtz pressure and temperature
derivatives, Gibbs/fugacity consistency, component permutation, molar-mass
independence of the EOS, ideal-gas limits, invalid inputs, and endpoint saturation.
Reference tables occur only in the test file.

Manifest: submission.toml. Entry file: src/PCSAFT.jl. Module: PCSAFT.
A reasoning-based review checked equations, coefficient transcription,
unit conversions, entropy conventions, derivative constraints, phase-root
selection, and rejection of trivial bubble solutions. Compilation and tests
were not executed because this delivery was explicitly tool-free.
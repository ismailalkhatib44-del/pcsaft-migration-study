# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT equation of state for one or two explicitly parameterized components.
Only the Julia standard library is used. Association and explicit polar
contributions are outside scope.

The interoperability manifest is `submission.toml`; its entry file is
`src/PCSAFT.jl`, defining module `PCSAFT`.

## Usage

Start Julia with `julia --project=.` from this directory.

    using PCSAFT

    m = [1.0000, 2.0020]
    sigma = [3.7039, 3.6184]
    epsilon = [150.03, 208.11]
    mass = [16.0425, 44.0956]
    kij = zeros(2, 2)
    x = [0.5, 0.5]

    state = evaluate_state(423.15, 8e6, x, m, sigma, epsilon,
                           mass, kij, "stable")
    pressure = evaluate_pressure(423.15, state.rho_mol_m3, x,
                                 m, sigma, epsilon, kij)
    bubble = bubble_point(250.0, x, m, sigma, epsilon, mass, kij)

Inspect `converged` before using a calculated state or bubble point.
Functions return named tuples. Fugacity coefficients are returned as their
natural logarithms in `lnphi`, in input component order.

Inputs use K, Pa, and mol/m3. Segment diameter `sigma_A` is in angstrom,
`epsilon_K` is epsilon/k in K, and the explicitly named molar-mass input is
in g/mol. Energies are J/mol, entropies J/(mol K), and the additional
`rho_mass_kg_m3` output is kg/m3.

The constants are R = 8.31446261815324 J/(mol K) and
NA = 6.02214076e23 mol^-1. One angstrom is 1e-10 m.
The implementation retains angstrom-based segment geometry internally.

Compositions must be nonnegative and sum to one within 1e-8; accepted
roundoff is normalized. Component parameters and molar masses must be
finite and positive. The finite interaction matrix must be symmetric with
zero diagonal, within 1e-12. Its roundoff-level asymmetry is removed.
No additional numerical bound is imposed on off-diagonal interaction values.

## Thermodynamic conventions

The reduced residual Helmholtz energy is a = Ares/(RT).
Pressure and caloric properties follow

    Z = 1 + rho * da/drho
    Ures = -R*T^2 * da/dT
    Hres = Ures + R*T*(Z-1)
    Sres(T,rho) = R*(-T*da/dT-a)
    Sres(T,P) = Sres(T,rho) + R*log(Z)
    Gres(T,P) = R*T*(a+Z-1-log(Z))

Temperature derivatives hold molar density and composition fixed.

`Sres_J_mol_K` returns Sres(T,rho). This convention matches the supplied
public reference values. Appendix A.48 instead gives the fixed-pressure
convention, which is also returned as `Sres_TP_J_mol_K`. The distinction is
applied uniformly to every input. `Ares_J_mol` is the residual Helmholtz
energy at the calculated temperature and density.

Component fugacities use unconstrained composition derivatives:

    mu_i_res/(RT) = a + Z - 1 + da/dx_i - sum(x_j * da/dx_j)
    lnphi_i = mu_i_res/(RT) - log(Z)

The code differentiates the complete hard-chain expression, including the
explicit composition-dependent chain weights. This also avoids propagating
the missing explicit chain-weight derivative in printed equation A.35.

## Numerical behavior

The energy uses Appendix A.3–A.19 and the complete Table 1 constants from
Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001),
1244–1260, DOI 10.1021/ie0003887.

A small internal forward differentiation type evaluates exact first and
second derivatives of the implemented expressions, up to floating-point
roundoff. Pressure, chemical potentials, and temperature derivatives all
come from the same energy function. A moment-ratio rearrangement and
`log1p` preserve the zero-density limit without division by density.

Density searches locate mechanically stable intervals, refine sampled
extrema to resolve narrow spinodal loops, and solve pressure using
safeguarded Newton iterations. The allowed packing fraction is below
pi/(3*sqrt(2)). `"vapor"` selects the lowest stable density root and
`"liquid"` the highest. When only one root exists, both selectors return it.
`"stable"` selects the root with lowest molar Gibbs energy at the specified
composition. This is homogeneous root selection, not a global mixture flash.

The binary bubble solver simultaneously enforces pressure equality and both
component chemical-potential equalities. It uses logarithmic density and
composition coordinates, multiple parameter-derived starting points, and
Newton steps with line search and regularization. Its numerical Jacobian
uses central differences; thermodynamic derivatives use forward
differentiation. Initial guesses use pure EOS saturation where available.
Composition endpoints reduce to pure saturation.

A bubble result is accepted only when its pressures and chemical potentials
agree, both phases are mechanically stable, the phase densities are
distinct in packing fraction, and the liquid and vapor lie on the outer
homogeneous branches. Above-critical, unresolved, or unsuccessful searches
return `converged=false`. Failure does not prove that no equilibrium exists.
Extremely near-critical states, very small saturation pressures, multiple
coexistence solutions, and strongly asymmetric parameters can require more
specialized continuation or stability analysis. No global tangent-plane
stability test is claimed.

Fixed-density pressure evaluation also permits mechanically unstable states
and negative calculated pressure; it reports `mechanically_stable`
separately. Zero density returns the exact ideal-gas limit. Invalid inputs
raise explicit errors; unsuccessful iterative results are marked false.

## Self-checks and delivery status

Run the included tests with:

    julia --project=. test/runtests.jl

The tests cover all 20 supplied public states, pressure reconstruction,
energy and entropy identities, finite-difference checks of pressure,
temperature and chemical-potential derivatives, component permutation,
identical-component reduction, dilute limits, input rejection, distinct
phase roots, binary bubble equilibrium, and a pure saturation endpoint.
Public comparison tolerances accommodate displayed rounding and small
physical-constant differences.

This submission was prepared under the frozen tool-free envelope.
Compilation and numerical tests were not executed. Reasoning-based review
checked coefficient transcription, unit conversions, derivative rules,
the entropy convention, composition derivatives, root selection, and
coexistence acceptance criteria. The manifest and all source and self-test
files are included in this project.
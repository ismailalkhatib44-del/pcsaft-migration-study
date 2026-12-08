# PCSAFT

Self-contained Julia implementation of non-associating Gross–Sadowski
PC-SAFT for one or two explicitly parameterized components. Only Julia
standard libraries are used.

Start Julia with `julia --project=.` and use:

    using PCSAFT
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    M = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    s = evaluate_state(298.15, 2e6, [0.5, 0.5],
                       m, sigma, epsilon, M, kij, "stable")
    @assert s.converged
    println((s.rho_mol_m3, s.Z, s.phi))

    p = evaluate_pressure(298.15, s.rho_mol_m3, [0.5, 0.5],
                          m, sigma, epsilon, kij)

    b = bubble_point(110.0, [0.2, 0.8],
                     m, sigma, epsilon, M, kij)
    @assert b.converged
    println((b.P_Pa, b.y_vapor,
             b.rho_liquid_mol_m3, b.rho_vapor_mol_m3))

Alternatively, use `include("src/PCSAFT.jl"); using .PCSAFT`.

Inputs use K, Pa, mol/m³, and g/mol for `molar_mass_g_mol`.
Segment diameters `sigma_A` use angstrom; `epsilon_K` is epsilon divided
by Boltzmann's constant, in K. Returned mass density is kg/m³, energies
are J/mol, and entropies are J/(mol K). Compositions must be nonnegative
and sum to one; rounding errors within 2e-8 are normalized. Parameter
vectors and the symmetric, zero-diagonal interaction matrix share component
order. Parameters m, sigma, epsilon, and molar masses must be positive.

Constants are R = 8.31446261815324 J/(mol K) and
N_A = 6.02214076e23 mol⁻¹. Boltzmann's constant is R/N_A. Internal molecular
density uses angstrom⁻³, obtained by multiplying molar density by
N_A × 10⁻³⁰. The physical packing-fraction domain ends just below
pi/(3 sqrt(2)).

## Scientific conventions and entropy repair

The Helmholtz formulation follows Gross and Sadowski, *Industrial &
Engineering Chemistry Research* 40 (2001), 1244–1260, DOI
10.1021/ie0003887, Appendix A. Full-precision dispersion coefficients
come from the supplied Fortran source. The missing inverse in the printed
right-hand side of A.11 is corrected.

Write a = Ares/(RT), with derivatives at fixed molar density and composition:

- Z = 1 + rho × da/drho.
- Hres = RT × (-T × da/dT + Z - 1).
- Ares = RT × a.
- Gres = RT × (a + Z - 1 - log(Z)).
- Sres(T,v) = -R × (a + T × da/dT).
- Sres(T,P) = Sres(T,v) + R × log(Z).
- ln(phi_i) = a + Z - 1 + da/dx_i - sum(x_j da/dx_j) - log(Z).

Appendix A.47 distinguishes entropy relative to an ideal gas at the same
temperature and density from entropy relative to an ideal gas at the same
temperature and pressure. The disclosed entropy discrepancies are accounted
for by this R log(Z) reference conversion.

`Sres_J_mol_K` now returns Sres(T,v), matching the supplied public entropy
column. `Sres_TP_J_mol_K` additionally returns Sres(T,P). Both follow the
same Helmholtz expression for arbitrary explicit parameters.

`Hres_J_mol` and `Gres_J_mol` use the same-temperature, same-pressure
ideal-gas reference. Thus Hres - T × Sres_TP = Gres. With the primary
entropy output, Hres - T × Sres = Ares + RT × (Z - 1).
Z is the total compressibility factor.

First derivatives of the Helmholtz expression are obtained by internal
forward differentiation. Exact second density derivatives drive pressure-root
refinement. Pressure, fugacity, and caloric evaluation use no finite differences.
The repair changes entropy reporting and its documentation/tests; the
pressure, enthalpy, fugacity, phase-selection, and bubble algorithms are retained.

## Phase selection and failures

Density roots are bracketed between numerically located spinodals. "vapor"
selects the lowest-density mechanically stable root and "liquid" the highest.
With one root, both names return that root. "stable" selects the root with
the lowest Gibbs energy at the requested composition; it does not perform
a mixture phase-stability or flash calculation.

The bubble solver equates pressure and component chemical potentials using
liquid density, vapor density, and vapor composition as unknowns. A damped
Newton solve uses a numerical Jacobian and parameter-based initial estimates.
Accepted solutions have positive pressure, stable density slopes, and distinct
phase densities. Pure endpoints reduce to a pure saturation calculation.
Above critical conditions or after numerical failure, `converged=false` is
returned. Coexistence with a density ratio below 1.001 is reported unsuccessful.

Invalid arguments raise `ArgumentError` or `DomainError`. Numerical
nonconvergence returns `converged=false`; check this field before using outputs.
Fixed-density pressure can be negative in an unstable part of an isotherm;
mechanical stability is returned separately.

## Verification and entry point

Run `julia --project=. -e 'using Pkg; Pkg.test()'`.

Included tests cover the 20 public density/Z/Helmholtz/enthalpy/entropy examples,
six fugacity examples, nine bubble examples, zero-density limits, pure endpoints,
input rejection, and both entropy-reference identities. Reference rows are
used only in tests.

This repair was tool-free; compilation and tests were not executed. The
self-check was an algebraic review of Appendix A.47, the entropy derivative,
and the corresponding energy identities. The supplied evaluator report
established that the prior density, fugacity, and bubble calculations passed.

The interoperability manifest is `submission.toml`; the entry file is
`src/PCSAFT.jl`, defining module `PCSAFT`.
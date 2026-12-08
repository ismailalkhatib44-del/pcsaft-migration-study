# PCSAFT

A self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT model for one or two explicitly parameterized components. Only Julia
standard libraries are used.

From the project directory, run `julia --project=.`:

```julia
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
```

Alternatively, use `include("src/PCSAFT.jl"); using .PCSAFT`.

Inputs use K, Pa, mol/m³, and g/mol for the explicitly named molar-mass input.
Segment diameters `sigma_A` use angstrom; `epsilon_K` means epsilon divided by
Boltzmann's constant, in K. Returned mass density is kg/m³. Residual energies
are J/mol and residual entropy is J/(mol K). Compositions must be nonnegative
and sum to one; only rounding errors within 2e-8 are normalized. Parameter
vectors and the symmetric, zero-diagonal interaction matrix share component
order. Parameters m, sigma, epsilon, and molar masses must be positive.

Constants are R = 8.31446261815324 J/(mol K) and
N_A = 6.02214076e23 mol⁻¹. Boltzmann's constant is R/N_A. Internal molecular
density uses angstrom⁻³, obtained by multiplying external molar density by
N_A × 10⁻³⁰. The physical packing-fraction domain ends just below
pi/(3 sqrt(2)).

## Scientific conventions

The Helmholtz formulation follows Gross and Sadowski, *Industrial &
Engineering Chemistry Research* 40 (2001), 1244–1260, DOI
10.1021/ie0003887, Appendix A. The full-precision dispersion coefficients
come from the supplied Fortran source. The missing inverse in the printed
right-hand side of A.11 is corrected.

Write a = Ares/(RT), with derivatives at fixed molar density and composition:

- Z = 1 + rho × da/drho.
- Hres = RT × (-T × da/dT + Z - 1).
- Gres = RT × (a + Z - 1 - log(Z)).
- Sres = (Hres - Gres)/T.
- ln(phi_i) = a + Z - 1 + da/dx_i - sum(x_j da/dx_j) - log(Z).

Residual enthalpy, entropy, and Gibbs energy reference an ideal gas at the
same temperature and pressure. Residual Helmholtz energy references an
ideal gas at the same temperature and density. Z is the total
compressibility factor; the public reference's displayed Z-1 is not Z.

The supplied public entropy column is not consistent with these
thermodynamic definitions and its own Ares/Hres/Z columns. For example,
PUB-01 implies Sres approximately -0.2023 J/(mol K), whereas its listed
value is -0.1768. This implementation uses Appendix A.46–A.50 and preserves
Hres - T Sres = Gres. It does not introduce case-dependent corrections to
reproduce that inconsistent column.

First derivatives of the single Helmholtz expression are obtained by
internal forward differentiation. Exact second density derivatives drive
pressure-root refinement. There are no finite differences in pressure,
fugacity, or caloric property evaluation.

## Phase selection and failures

Density roots are bracketed between numerically located spinodals. "vapor"
selects the lowest-density mechanically stable root and "liquid" the highest.
With one root, both names return that root. "stable" selects the root with
the lowest Gibbs energy at the requested composition; it does not perform
a mixture phase-stability or flash calculation.

The bubble solver equates pressure and total component chemical potentials
using liquid density, vapor density, and vapor composition as unknowns.
A damped Newton solve uses a numerical Jacobian and several parameter-based
initial estimates. Accepted solutions have positive pressure, stable density
slopes, and distinct phase densities. Pure endpoints are reduced to a pure
saturation calculation. Above critical conditions or after numerical failure,
the solver returns `converged=false`; failure is not a calculated bubble
point. Extremely close critical coexistence, where the density ratio is
below 1.001, is deliberately reported as unsuccessful.

Invalid arguments raise `ArgumentError` or `DomainError`. Numerical
nonconvergence returns `converged=false`. Check this field before using
outputs. A fixed-density pressure can be negative in a metastable or
unstable part of an isotherm; its mechanical stability is returned separately.

## Verification

Run `julia --project=. -e 'using Pkg; Pkg.test()'`.

Included tests cover the 20 public density/Z/Helmholtz/enthalpy examples,
six mixture fugacity examples, nine bubble examples, zero-density limits,
pure-component endpoints, input rejection, and thermodynamic identities.
Reference data occur only in tests.

This was a tool-free submission: tests and compilation were not executed.
The reasoning review checked moment-ratio algebra, angstrom/SI conversion,
the independent composition derivative convention, temperature derivatives
at fixed density, the inverse in C1, pressure-root selection, endpoint
handling, and bubble residual definitions.

The interoperability manifest is `submission.toml`; its entry file is
`src/PCSAFT.jl`, defining module `PCSAFT`.
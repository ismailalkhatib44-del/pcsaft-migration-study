# GrossPCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT model for one or two explicitly parameterized components. Only the
Julia standard library is required.

The interoperability manifest is `submission.toml`; its entry file is
`src/GrossPCSAFT.jl`, defining module `GrossPCSAFT`.

Run an example with:

    julia --project=. examples/basic.jl

Run the supplied checks with:

    julia --project=. test/runtests.jl

Alternatively, load the manifest entry with `include` and use
`.GrossPCSAFT`.

## Inputs and outputs

All component vectors have matching order. Temperature is K, pressure Pa,
molar density mol/m3, segment diameter `sigma_A` angstrom, energy parameter
`epsilon_K` K, and molar mass g/mol. Mole fractions must be nonnegative and
sum to one within 1e-8; rounding within that tolerance is normalized.
`kij` must be finite, symmetric, and have a zero diagonal. Symmetry and
diagonal tolerances are 1e-12.

The three interfaces are:

    evaluate_state(T, P, x, m, sigma_A, epsilon_K, mass, kij, phase)
    evaluate_pressure(T, rho, x, m, sigma_A, epsilon_K, kij)
    bubble_point(T, x_liquid, m, sigma_A, epsilon_K, mass, kij)

For example:

    using GrossPCSAFT
    s = evaluate_state(298.15, 1e6, [1.0], [1.0], [3.7039],
                       [150.03], [16.0425], zeros(1,1), "stable")
    s.converged
    s.rho_mol_m3
    s.Z
    exp.(s.lnphi)

State results include residual Helmholtz and enthalpy in J/mol, residual
entropy in J/(mol K), logarithmic fugacity coefficients, mass density in
kg/m3, residual Gibbs energy, and convergence status. `Z` is the complete
compressibility factor, including its ideal-gas contribution of one.

Residual Helmholtz energy is relative to an ideal gas at the same T and
density. Residual H, S, and G use an ideal gas at the same T and P:

    Hres/(RT) = -T * dares_dT_at_fixed_density + Z - 1
    Sres/R    = -T * dares_dT_at_fixed_density - ares + log(Z)
    Gres/(RT) = ares + Z - 1 - log(Z)

Here `ares = Ares/(RT)`. Consequently, `Gres = Hres - T*Sres` and
`Gres/(RT) = sum(x .* lnphi)`.

Constants are R = 8.31446261815324 J/(mol K) and
N_A = 6.02214076e23 mol^-1. Molecular number density in angstrom^-3 equals
molar density multiplied by N_A*1e-30. There is no hidden molar-mass
dependence in the molar EOS.

## Numerical behavior

Pressure and density derivatives, composition derivatives, and temperature
derivatives are obtained by an internal second-order forward derivative
type applied to one Helmholtz-energy implementation. Composition
derivatives hold other mole fractions independent, as required by A.33.

Density solutions are bracketed between stationary pressures and refined
with safeguarded Newton iteration. `"vapor"` selects the lowest
mechanically stable density root, `"liquid"` the highest, and `"stable"`
the root of minimum homogeneous Gibbs energy. With only one stable root,
all three choices return that root. The stable selector does not perform a
mixture flash or a global composition stability analysis.

The bubble solver uses EOS pure saturation calculations for initialization,
then solves pressure and chemical-potential equality with damped Newton
iterations and multiple starts. Final solutions are checked against the
outer liquid and vapor density roots and their fugacity equality.
Identical-phase solutions are rejected. Pure-fluid and exactly zero
composition endpoints use pure saturation directly.

A bubble point may not exist at the requested temperature and liquid
composition. Near-critical degeneracy, extreme parameters, or exhausted
starts can also prevent convergence. Such cases return `converged=false`
with NaN properties and a message. Invalid inputs produce clear exceptions;
nonfinite isotherm calculations produce a numerical error. Numerical root
enumeration and multiple starts do not constitute a proof of existence or
global uniqueness.

Fixed-density pressure accepts zero density and returns its exact limiting
values. It can also evaluate negative-pressure or mechanically unstable
states; `mechanically_stable` reports this separately. Packing fractions
at or above pi/(3*sqrt(2)) are rejected.

## Scientific migration and checks

The implementation follows the supplied Gross and Sadowski paper,
Ind. Eng. Chem. Res. 2001, 40, 1244–1260, and the full-precision coefficients
in the supplied Fortran `PERTPAR`. It retains the Lorentz–Berthelot mixing
rules and temperature-dependent segment diameters. Association and polar
contributions are outside scope.

The complete A.11 expression is inverted, following the source's explicit
erratum. Differentiation includes the explicit chain composition term
missing from printed A.35. The implementation avoids the legacy program's
implicit typing, inconsistent array declarations, uninitialized caloric
outputs, mutable COMMON blocks, and unconstrained density iteration.

The supplied public entropy column is not consistent with the supplied
A, H, and Z columns under Appendix A's thermodynamic identities. For
example, PUB-03 implies approximately -0.393 J/(mol K), whereas its listed
entropy is -0.2367. This implementation follows A.46–A.50 rather than
adjusting entropy to those inconsistent rows.

The test file includes all twenty public density, Z, and Helmholtz rows,
independent finite-difference derivative checks, Gibbs/fugacity and
caloric identities, component permutation and zero-fraction checks, input
validation, and pure/binary phase-equilibrium residual checks.

Reasoning-based self-review covered coefficient scaling, SI conversions,
zero-density limits, independent composition derivatives, the fixed-density
temperature derivative, density-branch selection, and exclusion of
identical-phase bubble solutions. No tools, compilation, or tests were
executed during this frozen tool-free submission; the tests are supplied
for subsequent execution.
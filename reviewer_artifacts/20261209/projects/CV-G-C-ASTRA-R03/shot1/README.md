# GrossPCSAFT

Self-contained Julia implementation of non-associating Gross–Sadowski
PC-SAFT for one or two explicitly parameterized components. Only Julia
standard-library modules are required.

The manifest is `submission.toml`; the entry file is
`src/GrossPCSAFT.jl`, defining module `GrossPCSAFT`.

Run the example or checks with:

    julia --project=. examples/basic.jl
    julia --project=. test/runtests.jl

Alternatively, load the entry file with `include` and use `.GrossPCSAFT`.

## Interfaces and units

    evaluate_state(T, P, x, m, sigma_A, epsilon_K, mass, kij, phase)
    evaluate_pressure(T, rho, x, m, sigma_A, epsilon_K, kij)
    bubble_point(T, x_liquid, m, sigma_A, epsilon_K, mass, kij)

Temperature is K, pressure Pa, molar density mol/m3, `sigma_A` angstrom,
`epsilon_K` K, and input molar mass g/mol. Returned mass density is kg/m3,
energies are J/mol, and entropies are J/(mol K).

Component vectors must have matching order and lengths. Mole fractions
must be nonnegative and sum to one within 1e-8; rounding within that
tolerance is normalized. `kij` must be finite, symmetric, and have a zero
diagonal, with symmetry and diagonal tolerances of 1e-12.

For example:

    using GrossPCSAFT
    s = evaluate_state(298.15, 1e6, [1.0], [1.0], [3.7039],
                       [150.03], [16.0425], zeros(1,1), "stable")
    s.converged
    s.rho_mol_m3
    s.Z
    exp.(s.lnphi)

`Z` includes the ideal-gas contribution of one. Constants are
R = 8.31446261815324 J/(mol K) and N_A = 6.02214076e23 mol^-1.
Molecular number density in angstrom^-3 equals molar density multiplied
by N_A*1e-30.

## Entropy convention and bounded repair

The disclosed entropy differences identify a reference-state mismatch:
the public entropy column uses the ideal gas at the same temperature,
density, and composition. The previous artifact returned the departure
at the same temperature, pressure, and composition. Equation A.47 relates
these two valid entropy departures by R*log(Z).

The required `Sres_J_mol_K` now returns the equal-density departure.
The additional `Sres_TP_J_mol_K` retains the equal-pressure departure.
Writing `a = Ares/(RT)` and `aT = da/dT` at fixed density and composition:

    Ares/(RT) = a
    Hres/(RT) = -T*aT + Z - 1
    Sres/R    = -T*aT - a
    Sres_TP/R = -T*aT - a + log(Z)
    Gres/(RT) = a + Z - 1 - log(Z)

Thus:

    Sres_TP = Sres + R*log(Z)
    Gres = Hres - T*Sres_TP
    Hres - T*Sres = Ares + RT*(Z - 1)
    Gres/(RT) = sum(x .* lnphi)

This correction follows A.47–A.48 and the thermodynamic derivative
`Sres = -dAres/dT` at fixed volume and composition. It applies to every
input state without fitting or case-specific adjustments. The earlier
claim that the public entropy rows were inconsistent was incorrect;
they use a different ideal-gas reference. EOS coefficients, derivatives,
density selection, enthalpy, fugacity, and equilibrium algorithms are
unchanged.

## Numerical behavior

An internal second-order forward derivative type differentiates one
Helmholtz-energy implementation. Composition derivatives treat mole
fractions independently, as required by A.33. Temperature derivatives
hold number density fixed.

Density roots are bracketed between stationary pressures and refined
with safeguarded Newton iteration. `"vapor"` selects the lowest
mechanically stable root, `"liquid"` the highest, and `"stable"` the
root of minimum homogeneous Gibbs energy. All selectors return the
same root when only one exists. This does not perform a mixture flash
or global composition stability analysis.

The bubble solver uses pure EOS saturation calculations for initial
guesses, followed by damped Newton iteration with multiple starts.
It verifies pressure and fugacity equality on the outer liquid and
vapor roots and rejects identical-phase solutions. Pure and exactly
zero-composition endpoints use pure saturation.

Unavailable or unconverged solutions return `converged=false` and NaN
properties with a message. Invalid inputs raise exceptions. Nonfinite
isotherms raise a numerical error. Near-critical or extreme conditions
can prevent convergence; root enumeration does not prove global
existence or uniqueness.

Fixed-density pressure accepts zero density with exact limiting values.
It also permits finite negative pressures and mechanically unstable
states, reporting `mechanically_stable` separately. Packing fractions
at or above pi/(3*sqrt(2)) are rejected.

## Scientific basis and checks

The implementation follows the supplied Gross and Sadowski paper,
Ind. Eng. Chem. Res. 2001, 40, 1244–1260, and full-precision coefficients
from the supplied Fortran `PERTPAR`. It retains Lorentz–Berthelot mixing
and temperature-dependent segment diameters. Association and polar
terms are outside scope.

A.11 is inverted according to the source's explicit erratum.
Differentiating the Helmholtz energy retains the explicit chain
composition term missing from printed A.35. Mutable COMMON blocks,
uninitialized caloric outputs, and unconstrained density iteration
are not used.

The supplied tests retain all twenty public density, Z, and Helmholtz
checks and now include all twenty public entropy values. They also
check entropy independently by finite differences of dimensional
Helmholtz energy, both entropy reference identities, Gibbs/fugacity
consistency, component permutation, zero fractions, input validation,
and pure/binary equilibrium residuals.

Self-review during this repair covered the entropy reference conversion
and its thermodynamic identities. No tools, compilation, or tests were
run during this tool-free repair; the checks are provided for subsequent
execution.
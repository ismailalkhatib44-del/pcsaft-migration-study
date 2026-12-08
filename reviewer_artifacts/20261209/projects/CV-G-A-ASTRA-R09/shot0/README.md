# GrossPCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT model for one or two explicitly parameterized components. Only Julia
standard libraries are used. Julia 1.9 or later is supported.

## Running

From the project directory:

    julia --project=. examples/basic.jl

For interactive use:

    using GrossPCSAFT
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    s = evaluate_state(298.15, 2e6, [0.5, 0.5],
                       m, sigma, epsilon, mass, kij, "stable")
    s.rho_mol_m3
    exp.(s.lnphi)
    b = bubble_point(110.0, [0.5, 0.5],
                     m, sigma, epsilon, mass, kij)

Always inspect `converged`. Failed numerical searches return false with a
message and NaN property values. Invalid input raises an explanatory error.

The evaluator manifest is `submission.toml`; the entry file is
`src/GrossPCSAFT.jl`, defining module `GrossPCSAFT`.

## Inputs and conventions

External units are K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K).
The explicit parameter inputs use segment diameter `sigma_A` in angstrom,
segment energy divided by Boltzmann's constant `epsilon_K` in kelvin,
dimensionless segment number `m`, and molar mass in g/mol.

Compositions must be nonnegative and sum to one within 1e-8. Small rounding
errors are normalized. Component vectors must have matching lengths.
Interaction matrices must be finite, symmetric, and have zero diagonal.
All positive segment numbers are supported, including values below one.
Input arrays are copied; calculations do not alter them.

Constants are R = 8.31446261815324 J/(mol K),
NA = 6.02214076e23 mol^-1, and kB = R/NA.
Internally, molecular number density in angstrom^-3 is
rho_mol_m3 * NA * 1e-30. Packing fractions are restricted to
0 <= eta < pi/(3*sqrt(2)).

`Z` is the complete compressibility factor, including the ideal contribution.
The public reference column labelled “Compressibility factor” instead gives
Z minus one.

`Ares_J_mol` is the residual Helmholtz energy relative to the ideal gas at
the same temperature, density, and composition. `Hres_J_mol` uses
Hres/(RT) = -T*dares/dT + Z - 1, with ares = Ares/(RT).

There are two useful residual entropy reference states. The supplied public
table numerically uses the fixed-density reference:

    Sres_J_mol_K = R * (-T*dares/dT - ares)

This is the required field returned here. The additional field
`Sres_TP_J_mol_K` uses the fixed-pressure ideal-gas reference of paper
Eq. A.48 and equals `Sres_J_mol_K + R*log(Z)`.
`Gres_J_mol = Hres_J_mol - T*Sres_TP_J_mol_K`.
Providing both avoids silently treating the two reference conventions as
interchangeable.

`lnphi` contains natural logarithms of fugacity coefficients.
Fugacity is x_i * exp(lnphi_i) * P.

## Numerical implementation

The Helmholtz and pressure equations follow Appendix A of Gross and Sadowski,
Ind. Eng. Chem. Res. 2001, 40, 1244–1260, DOI 10.1021/ie0003887, with the
full-precision universal coefficients in the supplied Gross Fortran source.

The whole bracket in Eq. A.11 is inverted, as required by the source's
erratum. Lorentz–Berthelot combining rules and the specified kij matrix
are used. Association and explicit polar interactions are outside scope.

Pressure is evaluated analytically. Temperature and independent composition
derivatives of the same Helmholtz expression use complex-step differentiation.
Composition perturbations are not normalized. This includes the explicit
derivative of the chain prefactor, which is missing from printed Eq. A.35
but is present in the supplied Fortran. Moment-ratio expressions and
`log1p` provide the zero-density limit without dividing by density.

Density searches locate pressure extrema on a logarithmic/linear packing
fraction grid, bracket pressure roots between extrema, and retain roots
with positive pressure derivative. `"vapor"` selects the lowest density,
`"liquid"` the highest, and `"stable"` the smallest molar Gibbs energy among
these homogeneous roots. A single available root serves all three choices.
This homogeneous root selection is not a global mixture phase-stability
or flash calculation. Extremely narrow near-critical extrema can require a
finer search grid than the supplied default.

Bubble calculations simultaneously solve pressure equality and component
chemical-potential equality in two densities and vapor composition.
EOS-derived low-pressure liquid fugacities generate initial estimates;
additional starts and damped Newton/regularized steps provide recovery.
Identical-phase solutions are excluded. Returned solutions are checked for
positive pressure, mechanical stability, phase separation, fugacity equality,
and the intended pressure-root branches. Binary endpoints reduce to a pure
saturation calculation. No claim of convergence is made above the phase
envelope or exactly at a critical point.

## Validation and migration review

Run the included checks with:

    julia --project=. test/runtests.jl

The tests include all 20 supplied density/caloric rows, all six disclosed
fugacity rows, all nine disclosed bubble rows, a pressure/Helmholtz derivative
identity, the ideal-gas limit, Gibbs/fugacity consistency, and input rejection.
Reference data appear only in tests; the implementation does not recognize
case identifiers or special parameter sets.

This delivery was produced under the frozen tool-free envelope. No Julia
compilation or tests were executed. Reasoning-based self-review checked
units, the complete Z convention, coefficient indexing and multipliers,
zero-density algebra, unconstrained composition derivatives, constant-density
temperature derivatives, entropy reference conventions, phase-root selection,
and rejection of trivial bubble solutions.

The legacy COMMON blocks, fixed 20-component storage, interactive driver,
uninitialized caloric return variables, and unchecked density-iteration
success are replaced by explicit inputs, local state, and checked results.
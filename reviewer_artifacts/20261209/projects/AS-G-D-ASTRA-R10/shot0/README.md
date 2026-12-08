# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT model for one or two components. Runtime calculations use explicit
parameters and Julia Base only. No external packages, executables, property
services, or reference-value lookups are used.

The interoperability manifest is `submission.toml`. Its entry file is
`src/PCSAFT.jl`, and its module is `PCSAFT`. Julia 1.9 or later is targeted.

## Loading and use

From the project directory, start `julia --project=.` and enter:

    using PCSAFT
    T = 298.15
    P = 8.0e6
    x = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    masses = [28.0134, 16.0425]
    kij = [0.0 0.030; 0.030 0.0]
    state = evaluate_state(T, P, x, m, sigma, epsilon, masses, kij, "stable")
    if state.converged
        pressure = evaluate_pressure(T, state.rho_mol_m3, x, m, sigma, epsilon, kij)
        phi = exp.(state.lnphi)
    end

A binary bubble-point example using propane and n-hexane parameters is:

    bubble = bubble_point(
        300.0, [0.5, 0.5],
        [2.0020, 3.0576], [3.6184, 3.7983], [208.11, 236.77],
        [44.0956, 86.1754], zeros(2, 2))

The manifest entry can also be loaded directly with
`include("src/PCSAFT.jl"); using .PCSAFT`.

## Interfaces and units

All functions return named tuples.

- `evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)`
  returns `rho_mol_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`,
  `lnphi`, and `converged`. Additional fields include pressure-reference
  entropy, residual Gibbs energy, mass density in kg/m3, packing fraction,
  pressure residual, and the number of admissible density roots.
- `evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`
  returns `P_Pa`, `Z`, `Ares_J_mol`, and `converged`, with density and
  mechanical-stability diagnostics.
- `bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)`
  returns `P_Pa`, normalized `y_vapor`, `rho_liquid_mol_m3`,
  `rho_vapor_mol_m3`, and `converged`, plus fugacity and pressure residuals.

Temperature is in K, pressure in Pa, and molar density in mol/m3. Segment
diameter is in angstrom, segment number is dimensionless, segment energy
is epsilon/k in K, and the explicitly named molar-mass input is in g/mol.
Energies are in J/mol and entropies in J/(mol K). Returned `Z` is the total
compressibility factor, not the `Z-1` displayed in the supplied public table.

The constants are R = 8.31446261815324 J/(mol K) and
N_A = 6.02214076e23 mol^-1. Internal molecular number density is
`rho_mol_m3 * N_A * 1e-30` in angstrom^-3. Packing fraction is a separate
dimensionless variable. Calculations stay below pi/(3sqrt(2)).

Inputs are copied. Parameter vectors must have length one or two, with the
same component order throughout. Segment numbers, diameters, energies, and
molar masses must be finite and positive. Segment numbers below one are
allowed. Fractions must be nonnegative and sum to one within 1e-10; only
roundoff within that tolerance is normalized. `kij` must be finite,
symmetric, and have zero diagonal, allowing a 1e-12 roundoff tolerance.

State temperature and pressure must be positive. Fixed-density evaluation
allows zero density and returns its analytic ideal-gas limit. Invalid
inputs raise an explanatory exception.

## Thermodynamic conventions

Write `a = Ares/(R*T)`, with `a_T` evaluated at fixed physical number
density and composition. The implementation uses:

    Z = 1 + rho_number * a_rho_number
    Ares = R*T*a
    Hres = R*T*(-T*a_T + Z - 1)
    Sres_J_mol_K = R*(-T*a_T - a)
    Sres_TP_J_mol_K = Sres_J_mol_K + R*log(Z)
    Gres = R*T*(a + Z - 1 - log(Z))

The supplied public entropy rows use the ideal-gas reference at the same
temperature and density. Accordingly, the required `Sres_J_mol_K` field
uses that convention. Appendix A.48 and the Fortran H_EOS routine use the
same-temperature-and-pressure reference, exposed separately as
`Sres_TP_J_mol_K`. The Gibbs identity is therefore
`Gres = Hres - T*Sres_TP_J_mol_K`.

Fugacity coefficients use the unconstrained composition derivatives:

    lnphi[i] = a + Z - 1 + a_x[i] - sum(x .* a_x) - log(Z)

Zero-fraction components retain finite infinite-dilution fugacity
coefficients when the EOS is otherwise regular. No logarithm of a mole
fraction is needed for homogeneous-state calculations.

## Numerical behavior

An internal forward-differentiation scalar supplies the first temperature,
composition, and number-density derivatives and the second density
derivative. The energy kernel is rearranged to avoid divisions by density,
and uses `log1p` and Horner polynomial evaluation.

Density solving scans the physical packing-fraction interval, refines
extrema of the pressure derivative, brackets pressure roots between
turning points, and uses safeguarded Newton iteration. Mechanically
unstable roots are excluded. `"vapor"` selects the smallest admissible
density, `"liquid"` the largest, and `"stable"` the minimum residual Gibbs
energy among admissible homogeneous roots at the specified composition.
A single admissible root serves all three selectors. This root selection
is not a global mixture phase-stability or flash calculation.

Bubble solving uses log pressure and a logit vapor composition, damped
Newton iteration, a fugacity-ratio fallback, and multiple initial estimates.
Liquid and vapor pressure branches are solved separately. Pure-composition
endpoints use bracketed pure-fluid fugacity equality. Collapsed phases
with a relative density separation at or below 1e-6 are not accepted.

Successful density solves normally target pressure error below
`2e-8 Pa + 2e-10*P`. A finite-precision fallback accepts at most
`2e-6 Pa + 2e-8*P`, with the actual residual returned. Bubble solutions
require maximum absolute log-fugacity residual below 2e-8 and distinct
mechanically stable phases.

Unsuccessful solves return `converged=false`, NaN result fields, and a
message. Callers must check `converged`. At fixed density, a successful
evaluation can have negative pressure or negative pressure slope;
`mechanically_stable` reports the slope test separately.

## Scientific basis and migration decisions

The model follows Gross and Sadowski, Industrial & Engineering Chemistry
Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887, and the supplied
PC_SAFT_PROP.f.

- Only hard-chain and dispersion terms are included.
- Full-precision PERTPAR coefficients are retained, including its explicit
  second-integral coefficient multipliers.
- The complete bracket in equation A.11 is inverted, as corrected in the
  supplied Fortran comments.
- Differentiating the complete chain expression includes the explicit
  composition derivative absent from printed A.35.
- Temperature derivatives hold physical density fixed, not packing fraction.
- Uninitialized caloric outputs, stale iteration quantities, COMMON blocks,
  and the source's broken standalone TEST call are not reproduced.
- The supplied fixture parameters take precedence over similarly named
  components in the paper. Component names exist only in the self-tests.

Association, explicit polar interactions, heat capacities, and general
multiphase flashes are outside this project's interface.

## Self-checks and submission status

Run `julia --project=. test/runtests.jl`. Alternatively, use Julia's
standard package test command.

The suite includes all 20 supplied public states, with tolerances allowing
their displayed rounding and the mandated modern gas constant. It also
checks pressure round trips, the ideal-gas and hard-sphere limits, finite
difference derivatives, component permutation, zero mole fractions,
Gibbs/fugacity identities, invalid inputs, binary bubble fugacity equality,
and a pure-component bubble endpoint. Public reference rows are confined
to `test/public_reference.csv`; runtime source never reads them.

Final review was reasoning-based using the supplied packet. No tools,
compilation, or numerical self-checks were executed before freezing this
artifact. The manifest is `submission.toml`; the entry file is
`src/PCSAFT.jl`.
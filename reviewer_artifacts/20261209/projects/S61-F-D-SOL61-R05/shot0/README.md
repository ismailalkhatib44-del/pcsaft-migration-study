# PCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one or
two components, based on Gross and Sadowski (2001), DOI 10.1021/ie0003887,
Table 1 and Appendix A. Association and polar contributions are outside
scope. Component parameters are explicit inputs; the implementation contains
no compound database or state lookup table.

The evaluator manifest is `submission.toml`. It identifies
`src/PCSAFT.jl`, module `PCSAFT`, and the functions `evaluate_state`,
`evaluate_pressure`, and `bubble_point`.

## Loading and use

Julia 1.9 or later is supported. Production code uses Julia Base only;
self-tests use the standard-library `Test` module.

From the project directory:

    include("src/PCSAFT.jl")
    using .PCSAFT

A pure methane homogeneous state:

    result = evaluate_state(
        298.15, 1.0e6, [1.0], [1.0], [3.7039], [150.03],
        [16.0425], zeros(1, 1), "stable")

A binary calculation with explicit parameters:

    x = [0.5, 0.5]
    m = [2.0020, 3.0576]
    sigma = [3.6184, 3.7983]
    epsilon = [208.11, 236.77]
    mass = [44.0956, 86.1754]
    kij = zeros(2, 2)

    state = evaluate_state(
        548.15, 8.0e6, x, m, sigma, epsilon, mass, kij, "stable")
    pressure = evaluate_pressure(
        548.15, state.rho_mol_m3, x, m, sigma, epsilon, kij)
    bubble = bubble_point(300.0, x, m, sigma, epsilon, mass, kij)

Inspect `converged` before using any numerical result. Results are
NamedTuples, with a descriptive `status` field. Failed searches return
`converged=false` and NaN required numerical outputs. Invalid inputs raise
`ArgumentError`, `DimensionMismatch`, or `DomainError`.

## Interfaces and units

All component vectors use the same order. Composition must be finite,
nonnegative, and sum to one within 1e-8; fractions are then normalized.
Parameters `m`, `sigma_A`, `epsilon_K`, and molar masses must be positive
and finite. `kij` must be finite, symmetric, and have a zero diagonal;
negative interaction parameters are supported.

External units are K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K).
`sigma_A` is in angstrom, `epsilon_K` is epsilon divided by Boltzmann's
constant in K, and input molar masses are in g/mol.

Constants are:

- R = 8.31446261815324 J/(mol K).
- Avogadro's constant = 6.02214076e23 mol^-1.
- Boltzmann's constant = R / Avogadro's constant.
- One angstrom = 1e-10 m.

Internal molecular number density in angstrom^-3 is the molar density
multiplied by Avogadro's constant and 1e-30.

`evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
molar_mass_g_mol, kij, phase)` returns `rho_mol_m3`, `Z`,
`Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`, `lnphi`, and `converged`.
Additional fields include mass density and pressure residual.
Temperature and pressure must be positive.

`evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`
returns `P_Pa`, `Z`, `Ares_J_mol`, and `converged`. Zero density returns
the ideal-gas limit. Prescribed densities can represent mechanically
unstable homogeneous states; the extra `mechanically_stable` and
`dP_drho` fields describe this. Packing fractions at or above
pi/(3*sqrt(2)) are rejected.

`bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
molar_mass_g_mol, kij)` requires two components and returns `P_Pa`,
normalized `y_vapor`, `rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and
`converged`. Endpoint compositions reduce to pure-fluid saturation.
Additional fields report log fugacity coefficients and their equilibrium
residual.

## Thermodynamic conventions

Let a = Ares/(R*T), with temperature derivatives taken at fixed molar
density and composition.

    Z = 1 + rho * a_rho
    Ares = R*T*a
    Hres = R*T*(-T*a_T + Z - 1)

`Z` is the total compressibility factor. The supplied public calculator
displays Z-1 in its compressibility field.

The public entropy rows follow the fixed-density reference:

    Sres_J_mol_K = -R*(a + T*a_T)

The additional `Sres_PT_J_mol_K` uses an ideal gas at the same temperature
and pressure, following Appendix A.48:

    Sres_PT_J_mol_K = Sres_J_mol_K + R*log(Z)

Consequently, residual Gibbs energy at the pressure reference satisfies:

    Gres/(R*T) = a + Z - 1 - log(Z) = sum(x .* lnphi)

Fugacity coefficients follow Appendix A.32-A.33. Composition derivatives
are unconstrained before subtracting their composition-weighted sum.
Differentiating the complete chain energy includes its explicit
composition dependence.

## Numerical behavior

An internal scalar jet computes first and second directional derivatives
of the residual Helmholtz energy. Moment ratios and `log1p` avoid
singular density divisions and improve dilute-limit evaluation.

Pressure isotherms are scanned for stationary points, with local slope
minima refined to help resolve nearby spinodals. Mechanically stable
segments are solved using bracketed Newton iterations. `"vapor"` selects
the lowest-density stable root, `"liquid"` the highest, and `"stable"`
the root with minimum homogeneous Gibbs energy. A single available root
serves all three phase requests.

`"stable"` compares homogeneous density roots at the specified composition.
It does not perform a mixture flash calculation.

Binary bubble points solve two log fugacity equalities in log pressure
and vapor logit coordinates. The search uses EOS-derived pure saturation
estimates and parameter-based initial guesses, damped Newton iterations,
and multiple starts. Vapor roots must lie on the branch connected to
zero density. Liquid roots use the final stable branch. Converged
solutions must have distinct packing fractions and pass homogeneous
root stability checks.

The finite scan and finite-precision nonlinear search do not guarantee
resolution of every critical or extreme-parameter state. Missing roots,
unresolved critical limits, and unsuccessful coexistence searches are
reported explicitly rather than returned as valid results.

## Self-checks and delivery record

Run the supplied checks with:

    julia --project=. test/runtests.jl

The suite includes all 20 supplied public rows with tolerances allowing
display rounding and small numerical differences. Independent checks
cover pressure and temperature derivatives, extensive-free-energy
chemical potentials, Gibbs identities, entropy references, permutation,
dilute limits, arbitrary parameters, density-root selection, binary and
endpoint coexistence, invalid inputs, and explicit numerical failures.

A reasoning-based review of equations, units, interfaces, and failure
paths was performed. No compilation, execution, or evaluator feedback
was available during this tool-free submission; the included tests have
not been run.
# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT model for one or two components. Inputs are explicit parameters.
The implementation uses Julia standard libraries only.

Julia 1.9 or later is required. The discovery manifest is `submission.toml`;
the entry file is `src/PCSAFT.jl`, which defines module `PCSAFT`.

## Usage

From the project directory, start Julia with `julia --project=.`.

    using PCSAFT

    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]       # angstrom
    epsilon = [89.223, 150.03]    # epsilon/k, K
    mass = [28.0134, 16.0425]     # g/mol
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.5, 0.5]

    state = evaluate_state(
        298.15, 8.0e6, x, m, sigma, epsilon, mass, kij, "stable"
    )

    if state.converged
        pressure = evaluate_pressure(
            298.15, state.rho_mol_m3, x, m, sigma, epsilon, kij
        )
        println(state)
        println(pressure)
    else
        println(state.message)
    end

A binary bubble calculation:

    bubble = bubble_point(
        320.0,
        [0.4, 0.6],
        [2.0020, 3.0576],
        [3.6184, 3.7983],
        [208.11, 236.77],
        [44.0956, 86.1754],
        zeros(2, 2)
    )
    println(bubble)

No parameter database is loaded. The example values are explicit inputs,
and every production calculation follows the same parameterized equations.

## Interfaces and units

`evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)`

Returns `rho_mol_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`,
`Sres_J_mol_K`, `lnphi`, and `converged`. Additional fields are
`rho_mass_kg_m3`, `P_Pa`, `Sres_TP_J_mol_K`, `Gres_J_mol`, and `message`.

`evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`

Returns `P_Pa`, `Z`, `Ares_J_mol`, `converged`, and `message`.
Zero density returns the ideal-gas limit. A negative calculated pressure
can be a finite homogeneous EOS result; this interface does not certify
mechanical stability.

`bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)`

Returns `P_Pa`, normalized `y_vapor`, `rho_liquid_mol_m3`,
`rho_vapor_mol_m3`, and `converged`, with a diagnostic message and maximum
log-fugacity residual. Exact pure-composition endpoints are supported.
A one-component input is also accepted for pure saturation.

Temperature is in K, pressure in Pa, and molar density in mol/m³.
Residual energies are J/mol and residual entropies J/(mol K).
The explicitly named parameter inputs use angstrom for `sigma_A`,
K for `epsilon_K`, and g/mol for `molar_mass_g_mol`.
Molar mass affects the mass-density conversion, not the EOS or equilibrium.

Vectors use identical component ordering. Mole fractions must be finite,
nonnegative, and sum to one within 1e-8; accepted rounding differences are
normalized. `kij` must be finite, symmetric, and zero on its diagonal.
Segment numbers, diameters, energy parameters, and molar masses must be
positive. Segment numbers below one are allowed.

## Thermodynamic conventions

The reduced residual Helmholtz energy is a = Ares/(R T).
The implementation uses:

- Z = 1 + rho times the density derivative of a.
- Hres/(R T) = -T times the fixed-density temperature derivative of a + Z - 1.
- Sres(T,rho)/R = -T times the fixed-density temperature derivative of a - a.
- Sres(T,P) = Sres(T,rho) + R log(Z).
- Gres(T,P)/(R T) = a + Z - 1 - log(Z).

The supplied public entropy rows are consistent with the fixed-density
reference. Consequently, the required `Sres_J_mol_K` field reports
Sres(T,rho). The additional `Sres_TP_J_mol_K` field reports the
fixed-pressure reference in paper equation A.48. Use the latter in
Gres = Hres - T Sres(T,P).

`Z` is the full compressibility factor. The supplied public website display
was Z - 1.

Fugacity coefficients follow A.32–A.33. Mole-fraction derivatives hold the
other mole fractions independent internally; perturbations are not
renormalized. Differentiating A.4 directly includes the explicit
-(m_k - 1) log(g_kk) composition term absent from printed A.35.

## Equations and constants

The scientific source is the supplied Gross and Sadowski paper,
“Perturbed-Chain SAFT: An Equation of State Based on a Perturbation Theory
for Chain Molecules,” Industrial & Engineering Chemistry Research 40
(2001), 1244–1260, DOI 10.1021/ie0003887.

The implementation uses Table 1 and Appendix A:

- A.4–A.9: hard-chain Helmholtz contribution and segment diameters.
- A.10–A.19: dispersion energy, mixing rules, and polynomial coefficients.
- A.22–A.31: pressure and analytic compressibility expressions.
- A.32–A.33 and A.46–A.50: chemical potentials and residual properties.

The hard-sphere formulas are rearranged using density-independent moment
ratios, so their zero-density limit does not contain 0/0 expressions.
Complex-step differentiation of the same Helmholtz implementation supplies
temperature and independent-composition derivatives. Density derivatives
of pressure used for root finding are also evaluated by complex steps.
The equilibrium solver uses numerical Jacobians of its full residual.

Constants:

- R = 8.31446261815324 J/(mol K).
- Avogadro constant = 6.02214076e23 mol⁻¹.
- Boltzmann constant = R divided by the Avogadro constant.
- One angstrom = 1e-10 m.

Internal molecular density in angstrom⁻³ equals external molar density
times the Avogadro constant times 1e-30.

Association, explicit polar terms, ideal-gas heat capacities, and
temperature-dependent binary interaction parameters are outside scope.

## Solvers and failures

The physical search interval is 0 < eta < pi/(3 sqrt(2)), with a small
numerical margin below the upper endpoint. Density searches locate
spinodals and refine positive-slope pressure branches. Additional local
minimization of sampled slope minima helps resolve narrow subcritical
intervals.

`"vapor"` selects the lowest-density mechanically stable root;
`"liquid"` selects the highest-density mechanically stable root.
If only one such root exists, either request returns it.
`"stable"` minimizes molar Gibbs energy among homogeneous roots at the
specified composition. It does not perform a global mixture phase-split
or tangent-plane stability calculation.

Bubble calculations use multiple pressure and composition initial guesses,
followed by damped nonlinear solution of pressure equality and two
component fugacity equalities. Final checks require positive pressure,
mechanically stable phase roots, correct root selection at each phase's
composition, and separation from the trivial identical-state solution.
There is no imposed ordering of molar densities across different
compositions. Pure endpoints use a bracketed Gibbs-equality saturation
calculation.

Finite searches cannot guarantee discovery of every coexistence solution
for every parameter set. Nearly critical states, very small saturation
pressures, and parameters outside useful Float64 numerical range may fail.
A failed calculation returns `converged=false` with NaN result fields, or
raises a clear numerical-domain error. Invalid input raises an argument
or domain error. Successful homogeneous states are not evidence of
global mixture stability.

## Self-checks and frozen-delivery status

Run the included tests with:

    julia --project=. test/runtests.jl

The suite includes all 20 supplied public reference rows with allowances
for displayed rounding and constants, pressure–density round trips,
thermodynamic identities, independent finite-difference derivative checks,
component permutation, pure-component limits, saturation and binary
fugacity closure, and input validation.

The public fixture is confined to `test/public_reference.csv`. Production
code does not read it or identify reference cases.

Final consistency checks were reasoning-based only. No compiler, Julia
runtime, external tools, or evaluator feedback were available during
preparation. The included numerical tests have not been executed.
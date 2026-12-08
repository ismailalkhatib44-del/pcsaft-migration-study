# PCSAFT

Self-contained Julia implementation of non-associating Gross–Sadowski
PC-SAFT for one or two explicitly parameterized components. Only Julia
standard libraries are used.

## Loading and use

Start Julia 1.9 or later with `julia --project=.` and use:

    using PCSAFT

    m = [1.0000, 2.0020]
    sigma_A = [3.7039, 3.6184]
    epsilon_K = [150.030, 208.110]
    molar_mass_g_mol = [16.0425, 44.0956]
    kij = zeros(2, 2)
    x = [0.4, 0.6]

    state = evaluate_state(
        320.0, 2.0e6, x, m, sigma_A, epsilon_K,
        molar_mass_g_mol, kij, "stable"
    )

    pressure = evaluate_pressure(
        320.0, 1000.0, x, m, sigma_A, epsilon_K, kij
    )

Always inspect `converged` before using numerical results. Fugacity
coefficients are returned as `lnphi`; ordinary coefficients are
`exp.(state.lnphi)` when representable.

A binary bubble example:

    bubble = bubble_point(
        298.15, [0.5, 0.5],
        [2.0020, 3.0576],
        [3.6184, 3.7983],
        [208.110, 236.770],
        [44.0956, 86.1754],
        zeros(2, 2)
    )

Pure saturation is also supported:

    saturation = bubble_point(
        150.0, [1.0], [1.0], [3.7039], [150.03],
        [16.0425], zeros(1, 1)
    )

Alternatively, load `src/PCSAFT.jl` with `include` and use `.PCSAFT`.

## Interfaces and validation

`evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
molar_mass_g_mol, kij, phase)` returns:

- `rho_mol_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`;
- `lnphi`, `converged`, and `message`;
- `rho_kg_m3`, `P_Pa`, `Gres_J_mol`, and `Sres_TP_J_mol_K`.

Successful states also report their pressure residual and the number of
mechanically stable roots found.

`evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`
returns `P_Pa`, `Z`, `Ares_J_mol`, `converged`, and `message`.

`bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
molar_mass_g_mol, kij)` returns `P_Pa`, normalized `y_vapor`,
`rho_liquid_mol_m3`, `rho_vapor_mol_m3`, `converged`, and `message`.
Successful results also include an equilibrium residual.

All vectors use the same component order. Mole fractions must be finite,
nonnegative, and sum to one within 1e-10; only normalization roundoff is
removed. Zero mole fractions and binary pure endpoints are supported.
Segment numbers, diameters, energy parameters, and molar masses must be
finite and positive. Segment numbers below one are allowed. The interaction
matrix must be finite, symmetric, and have zero diagonal.

Invalid dimensions or values raise `ArgumentError`. Numerical failures
return `converged=false`, NaN properties, and an explanatory message.
Extreme parameters can exceed floating-point representability.

## Units and residual conventions

External units are K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K).
Explicitly named parameter inputs are `sigma_A` in angstrom, `epsilon_K`
in K, and `molar_mass_g_mol` in g/mol.

Constants:

    R = 8.31446261815324 J/(mol K)
    N_A = 6.02214076e23 1/mol
    k_B = R/N_A J/K

Internal molecular number density in angstrom^-3 equals molar density
times `N_A * 1e-30`. Packing fraction is
`eta = (pi/6) * rho_number * sum(x .* m .* d.^3)`.

Writing `a = Ares/(RT)` and using molar density `rho`:

    Z = 1 + rho * da/drho
    P = rho * R * T * Z
    Ares = R*T*a
    Hres = R*T*(-T*da/dT + Z - 1)
    Sres = R*(-T*da/dT - a)
    Sres_TP = Sres + R*log(Z)
    Gres = R*T*(a + Z - 1 - log(Z))

Temperature derivatives hold density and composition fixed.
`Ares_J_mol` and `Sres_J_mol_K` use the ideal gas at the same temperature,
density, and composition. This entropy convention matches the supplied
public reference. `Sres_TP_J_mol_K` uses the ideal gas at the same temperature,
pressure, and composition, following equations A.47–A.48.

The resulting identities are:

    Hres - T*Sres = Ares + R*T*(Z - 1)
    Gres = Hres - T*Sres_TP
    Gres/(R*T) = sum(x .* lnphi)

Composition coordinates are differentiated independently at fixed
temperature and total density before applying:

    mu_i_res/(RT) = a + Z - 1 + da/dx_i - sum(x_j * da/dx_j)
    lnphi_i = mu_i_res/(RT) - log(Z)

## Bounded repair

The disclosed entropy discrepancies correspond, within the reference
precision, to the `R*log(Z)` conversion between the two entropy reference
states in equation A.47. The previous artifact returned the same-T,P
entropy under the public `Sres_J_mol_K` name, while the public values use
the same-T,density entropy.

The repair removes that conversion from `Sres_J_mol_K` and exposes the
same-T,P value separately as `Sres_TP_J_mol_K`. The Helmholtz kernel,
temperature derivatives, enthalpy, pressure, fugacity, and equilibrium
algorithms are unchanged. No fitted correction or case-specific runtime
data are used. The earlier claim that the public caloric values were
inconsistent is withdrawn: their identities must use the correct entropy
reference state.

Tests and the public diagnostic now distinguish these conventions.
The diagnostic evaluates the public identity as
`Hres - T*Sres - Ares - R*T*(Z-1)`.

## Numerical method and limitations

One Helmholtz kernel supplies the hard-chain and dispersion contributions.
Internal second-order forward differentiation supplies pressure, caloric,
composition, and equilibrium derivatives. Production thermodynamic
derivatives do not use numerical differencing.

The hard-sphere energy is rearranged to avoid division by density.
Contact logarithms use `log1p`; dispersion polynomials use Horner
evaluation. Zero density returns the ideal-gas limit. The fixed-density
interface can evaluate mechanically unstable isotherm portions, including
finite negative pressures.

Density searches use a logarithmic/linear packing-fraction grid, spinodal
refinement, derivative-extremum searches, and safeguarded Newton solves.
Final properties are recalculated at the accepted density. Packing
fractions above `pi/(3*sqrt(2))` are excluded.

Phase selection:

- `"vapor"` selects the lowest mechanically stable density root.
- `"liquid"` selects the highest mechanically stable density root.
- `"stable"` minimizes Gibbs energy among those homogeneous roots.

All selectors return the sole root when only one exists. This is not a
global mixture stability analysis or a flash calculation.

Binary bubbles solve pressure equality and both fugacity equalities with
analytic Jacobians, damped Newton steps, regularized fallback steps, and
multiple starts. Acceptance requires positive pressure, mechanically
stable phases, matching fugacities, and distinct densities.

Searches are finite and cannot guarantee detection of every root for
arbitrary parameters. Binary phases with relative density separation
below 1e-4 are not accepted as resolved. Near-critical or extreme
conditions can return failure. Association, explicit polar terms, solids,
general flash, and liquid-liquid equilibrium interfaces are outside scope.

## Provenance and checks

The equations follow the supplied Gross and Sadowski paper,
Ind. Eng. Chem. Res. 2001, 40, 1244–1260, DOI 10.1021/ie0003887,
particularly Appendix A. Universal constants retain the higher precision
of the supplied `PC_SAFT_PROP.f`.

The reciprocal in equation A.11 is included. Differentiating the complete
hard-chain energy includes the explicit composition term
`-(m_i-1)*log(g_ii)` omitted from printed equation A.35.
The BMCSL pressure expression retains the correct Carnahan–Starling limit.

Run self-checks:

    julia --project=. test/runtests.jl

Or:

    julia --project=. -e 'using Pkg; Pkg.test()'

Checks cover validation, zero density, the hard-sphere limit, independent
finite-difference derivatives, both entropy conventions, Gibbs identities,
pressure round trips, mass conversion, component permutation, pure limits,
and coexistence residuals.

Run the public-data diagnostic:

    julia --project=. test/public_reference.jl

It reports all 20 supplied states and their reference identity residuals.
`within_display_rounding` uses half of each displayed final digit; this
diagnostic is separate from the evaluator's tolerances. Public rows reside
only in test files and are never read by the EOS.

The manifest is `submission.toml`; the entry file is `src/PCSAFT.jl`.
The repair was reviewed algebraically against A.47 and the disclosed
differences. No tools, compilation, or execution were used during this
repair; the revised self-checks have not been run.
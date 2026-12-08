# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT equation of state for one or two explicitly parameterized components.
Only Julia standard libraries are used. No thermodynamic package, executable,
network service, or reference-state lookup is called.

## Loading and use

Use Julia 1.9 or later from the project directory:

    julia --project=.

Then:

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

Always inspect `converged` before using numerical results. State calculations
return logarithmic fugacity coefficients as `lnphi`; obtain ordinary
coefficients with `exp.(state.lnphi)` when that conversion is representable.

A binary bubble example, using propane and n-hexane parameters:

    bubble = bubble_point(
        298.15, [0.5, 0.5],
        [2.0020, 3.0576],
        [3.6184, 3.7983],
        [208.110, 236.770],
        [44.0956, 86.1754],
        zeros(2, 2)
    )

Pure saturation is also available by supplying one component, or a binary
liquid composition equal to a pure endpoint:

    saturation = bubble_point(
        150.0, [1.0], [1.0], [3.7039], [150.03],
        [16.0425], zeros(1, 1)
    )

The module can alternatively be loaded directly:

    include("src/PCSAFT.jl")
    using .PCSAFT

## Contract interfaces

`evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
molar_mass_g_mol, kij, phase)` returns:

- `rho_mol_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`;
- `lnphi`, `converged`, and a diagnostic `message`;
- additional `rho_kg_m3`, `P_Pa`, and `Gres_J_mol` fields.

Successful states also report their relative pressure residual and the number
of mechanically stable roots found.

`evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`
returns `P_Pa`, `Z`, `Ares_J_mol`, `converged`, and `message`.

`bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
molar_mass_g_mol, kij)` returns `P_Pa`, normalized `y_vapor`,
`rho_liquid_mol_m3`, `rho_vapor_mol_m3`, `converged`, and `message`.
A successful result also includes an equilibrium residual.

All component vectors use the same ordering. Mole fractions must be finite,
nonnegative, and sum to one within 1e-10; only this small normalization
roundoff is removed. Zero mole fractions are supported. Segment numbers,
diameters, energy parameters, and molar masses must be finite and positive.
Segment numbers below one are allowed. The interaction matrix must be finite,
symmetric, and have zero diagonal. No additional bound is imposed on its
off-diagonal values.

Invalid argument dimensions or values raise `ArgumentError`. Numerical
failures return `converged=false`, NaN property fields, and an explanatory
message. Extremely large or small otherwise valid parameters can exceed
floating-point representability and are treated as numerical failures.

## Units and definitions

External units are K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K).
The input names explicitly identify the exceptions:

- `sigma_A`: angstrom;
- `epsilon_K`: epsilon/k in K;
- `molar_mass_g_mol`: g/mol;
- `m`, mole fractions, and `kij`: dimensionless.

The constants are:

    R = 8.31446261815324 J/(mol K)
    N_A = 6.02214076e23 1/mol
    k_B = R/N_A J/K

The internal molecular number density in angstrom^-3 is the molar density
multiplied by `N_A * 1e-30`. Packing fraction is separately defined as
`eta = (pi/6) * rho_number * sum(x .* m .* d.^3)`.

Writing `a = Ares/(RT)` and using molar density `rho`, the implementation uses:

    Z = 1 + rho * da/drho
    P = rho * R * T * Z
    Ares = R*T*a
    Hres = R*T*(-T*da/dT + Z - 1)
    Sres = R*(-T*da/dT - a + log(Z))
    Gres = R*T*(a + Z - 1 - log(Z))

Temperature derivatives hold density and composition fixed. Helmholtz energy
is the residual relative to the ideal gas at the same temperature and density.
Entropy uses the temperature-and-pressure residual convention of Appendix A,
including the `R*log(Z)` correction.

Composition coordinates are differentiated independently at fixed temperature
and total density before applying:

    mu_i_res/(RT) = a + Z - 1 + da/dx_i - sum(x_j * da/dx_j)
    lnphi_i = mu_i_res/(RT) - log(Z)

Consequently, `Gres = Hres - T*Sres` and
`Gres/(RT) = sum(x .* lnphi)`.

## Numerical method and scope

The hard-chain and dispersion contributions share one Helmholtz kernel.
Internal second-order forward differentiation supplies pressure derivatives,
caloric derivatives, composition derivatives, and equilibrium Jacobians.
No numerical differencing is used for production thermodynamic derivatives.

The hard-sphere energy is algebraically rearranged to avoid divisions by
density. Contact logarithms use `log1p`, and dispersion polynomials use
Horner evaluation. The fixed-density interface accepts zero density and
returns its ideal-gas limit. It also evaluates unstable isotherm portions;
a finite negative pressure there is an EOS evaluation, not a selected
equilibrium state.

Density searches use a logarithmic/linear packing-fraction grid, refine
spinodal brackets, and search sampled derivative extrema for narrow
spinodal pairs. Each detected stable interval is solved with safeguarded
Newton iteration. Final properties are recalculated at the accepted density.
Packing fractions above the close-packing bound `pi/(3*sqrt(2))` are excluded.

Phase selection means:

- `"vapor"` selects the lowest mechanically stable density root.
- `"liquid"` selects the highest mechanically stable density root.
- `"stable"` minimizes molar Gibbs energy among the mechanically stable
  homogeneous roots at the supplied composition.

When there is only one root, all three selectors return that root. This
selection is not a global mixture stability analysis or a flash calculation.

Binary bubbles solve pressure equality and both component fugacity equalities
using logarithmic densities and a vapor-composition log-odds variable.
The solver uses analytic Jacobians, damped Newton steps, regularized fallback
steps, and several pressure/composition starting states. Pure-component
saturation estimates are obtained from the same EOS where available.
Acceptance requires positive pressure, mechanically stable phases, matching
pressure and fugacities, and distinct densities.

The searches are finite numerical algorithms, not proofs that every possible
root has been found for arbitrary parameters. Coalescing phases within a
relative density separation of 1e-4 are not accepted as resolved binary
bubbles. Near-critical, extreme low-pressure, or difficult parameter cases
can therefore return failure. No association, explicit polar term, solids,
general flash, or liquid-liquid equilibrium interface is included.

## Scientific provenance and final review

The implementation follows the supplied Gross and Sadowski paper,
Ind. Eng. Chem. Res. 2001, 40, 1244–1260, DOI 10.1021/ie0003887,
particularly Appendix A, together with the higher-precision universal
coefficients in the supplied `PC_SAFT_PROP.f`.

The reciprocal required in equation A.11 is included. Differentiating the
complete hard-chain energy automatically includes the explicit
`-(m_i-1)*log(g_ii)` composition term missing from printed equation A.35.
The legacy uninitialized caloric-output assignments and stale density-iterate
properties are not reproduced.

Final review corrected an earlier planning statement: the supplied
`P_EOS` hard-sphere term containing `zeta2^3/zeta0 * (3-zeta3)` is consistent
with equation A.26. It does not require the previously suggested `3/eta-1`
replacement. The delivered Helmholtz kernel and its pressure derivative
retain the correct BMCSL expression. A Carnahan–Starling limit self-check
specifically covers this point.

The public table's field displayed as compressibility is interpreted as Z-1,
as directed by the supplied reference metadata. The diagnostic fixture stores
the derived total Z.

The public caloric fields do not all satisfy the paper's residual-property
identities. For example, the listed PUB-03 Ares, Hres, and Z imply entropy
approximately -0.393 J/(mol K), rather than its listed -0.2367.
The runtime equations are not adjusted to reproduce mutually inconsistent
reference fields. All public rows are confined to diagnostic test files.

## Self-checks and comparison

Run the invariant and derivative checks with:

    julia --project=. test/runtests.jl

Or use Julia's standard package test entry point:

    julia --project=. -e 'using Pkg; Pkg.test()'

The checks cover input validation, zero density, the hard-sphere limit,
independent finite-difference derivatives, pressure round trips, Gibbs
identities, mass conversion, component permutation, pure limits, and
coexistence residuals.

Run the independent public-data diagnostic with:

    julia --project=. test/public_reference.jl

It reports deviations for all 20 supplied states and the residual-property
identity error already present in each reference row. Its
`within_display_rounding` column compares against half of the displayed
last digit for each field. That diagnostic is deliberately separate from
the invariant tests and does not fit, replace, or dispatch the EOS by case.

## Delivery note

The interoperability manifest is `submission.toml`; the entry file is
`src/PCSAFT.jl`. Final review checked the equations, derivative conventions,
units, interface fields, failure paths, and project structure by reasoning.
The tool-free delivery envelope allowed no compilation or execution:
the included self-checks have not been run, and no evaluator results are
claimed.
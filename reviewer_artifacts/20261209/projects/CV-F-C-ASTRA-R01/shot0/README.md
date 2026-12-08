# PCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one or two components, using only Julia standard libraries.

The interoperability manifest is `submission.toml`; the entry file is `src/PCSAFT.jl`.

## Usage

From the project directory, start `julia --project=.` and load the package:

    using PCSAFT

    m = [1.0000, 2.0020]
    sigma = [3.7039, 3.6184]
    epsilon = [150.030, 208.110]
    mass = [16.0425, 44.0956]
    kij = zeros(2, 2)
    x = [0.5, 0.5]

    state = evaluate_state(
        423.15, 2.0e6, x, m, sigma, epsilon, mass, kij, "stable"
    )

    pressure = evaluate_pressure(
        423.15, state.rho_mol_m3, x, m, sigma, epsilon, kij
    )

A binary bubble example:

    bubble = bubble_point(
        330.0, [0.5, 0.5],
        [2.0020, 3.0576], [3.6184, 3.7983], [208.110, 236.770],
        [44.0956, 86.1754], zeros(2, 2)
    )

The entry file can alternatively be loaded directly with
`include("src/PCSAFT.jl"); using .PCSAFT`.

Always inspect `converged` before consuming results. Invalid inputs raise `ArgumentError`. An unsuccessful phase calculation returns `converged=false` and a diagnostic message, or raises a numerical error if a scalar root calculation cannot be completed.

## Inputs and conventions

- Temperature: K; pressure: Pa; molar density: mol/m3.
- Segment number `m`: positive and dimensionless; values below one are allowed.
- `sigma_A`: angstrom; `epsilon_K`: epsilon/k in K.
- Molar mass input: g/mol, as specified by the interface.
- Mass density output: kg/m3; energies: J/mol; entropy: J/(mol K).
- Compositions must be nonnegative and sum to one within 1e-8. Roundoff within that tolerance is normalized.
- `kij` must be finite, symmetric, and have zero diagonal.
- Constants: R = 8.31446261815324 J/(mol K), Avogadro constant = 6.02214076e23 mol^-1, and 1 angstrom = 1e-10 m.

`Z` is the total compressibility factor, including the ideal contribution of one. Fugacity coefficients are returned as `lnphi` in component order.

`Ares_J_mol` is the Helmholtz departure from an ideal gas at the same temperature, density, and composition. `Hres_J_mol` follows Appendix A.46.

The supplied public entropy values use the ideal-gas reference at the same temperature and density:

    Sres / R = -T * dares_dT - ares

That convention is returned as `Sres_J_mol_K`. The additional field `Sres_TP_J_mol_K` uses the same-temperature, same-pressure ideal reference of Appendix A.48:

    Sres_TP = Sres + R * log(Z)

Consequently `Hres - T*Sres_TP = Gres`, and
`sum(x .* lnphi) = Gres/(R*T)`.

## Scientific implementation

The equations and universal coefficients come from Gross and Sadowski,
*Industrial & Engineering Chemistry Research* 40 (2001), 1244–1260,
DOI 10.1021/ie0003887, as supplied in the task packet.

The implementation uses Appendix A.4–A.19 for residual Helmholtz energy, Lorentz–Berthelot mixing, and Appendix A.22 for pressure. The hard-sphere contact expression follows A.7, including the squared denominator in its middle term. A moment-ratio rearrangement and `log1p` provide a regular zero-density limit.

Scalar forward differentiation supplies temperature and independent-composition derivatives. Composition differentiation includes the explicit chain-composition term obtained from A.4. This avoids propagating the omission in the printed A.35. Pressure and its density slope are derived consistently from the same Helmholtz model.

Density solving brackets spinodals and then searches mechanically stable monotone pressure intervals. `"vapor"` selects the lowest-density root; `"liquid"` selects the highest-density root. With one root, both select that root. `"stable"` selects the minimum homogeneous Gibbs energy at the specified composition. It is not a global mixture stability analysis or a flash calculation.

The bubble solver enforces equal pressure and both component chemical potentials. It uses damped Newton iteration, parameterized EOS initial guesses, and multistart fallback. It verifies distinct densities, mechanical stability, and the requested density branches before reporting success. Endpoint compositions use pure saturation. A missing solution or failed iteration is reported explicitly. Near-critical states with density ratios below 1.0001 are not reported as distinct coexistence states. The solver does not establish global stability against additional liquid phases.

Association, polarity, solids, and ideal-gas heat capacities are outside scope. Packing fractions at or above the hard-sphere close-packing limit are rejected.

## Self-checks and delivery note

Run the supplied tests with:

    julia --project=. -e 'using Pkg; Pkg.test()'

Tests cover all 20 supplied public states, pressure inversion, Gibbs and entropy identities, independent finite-difference derivative checks, component permutation, input validation, the zero-density limit, and binary bubble fugacity closure.

Reasoning-based review checked coefficient transcription, unit conversion, density derivatives, independent composition derivatives, residual-property reference states, and rejection of trivial bubble solutions. No compilation or tests were executed in the frozen tool-free attempt; the test suite is supplied for the runner.
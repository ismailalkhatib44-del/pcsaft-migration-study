# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for one or two components. The library accepts explicit component parameters and uses only Julia Base. It contains no compound database, external thermodynamic implementation, executable calls, or reference-result lookup in its calculation paths.

Julia 1.9 or later is supported.

## Load and run

From the project directory, run:

- `julia --project=. examples/titan_demo.jl`
- `julia --project=. test/runtests.jl`

The package can be loaded with `using TitanPCSAFT`. The evaluator can instead include the source file identified by `submission.toml`.

A binary example:

    using TitanPCSAFT

    x = [0.2, 0.8]
    m = [1.2414, 1.0000]
    sigma = [3.2992, 3.7039]
    epsilon = [89.2230, 150.0300]
    masses = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    state = evaluate_state(
        90.0, 1.5e5, x, m, sigma, epsilon, masses, kij, "liquid",
    )

    if state.converged
        pressure = evaluate_pressure(
            90.0, state.rho_mol_m3, x, m, sigma, epsilon, kij,
        )
    end

    bubble = bubble_point(
        110.0, [0.1, 0.9], m, sigma, epsilon, masses, kij,
    )

A pure-fluid call uses length-one vectors and a `1 × 1` zero interaction matrix.

## Interfaces and units

`evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)` returns:

- `rho_mol_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`
- `lnphi` and `converged`
- additional `rho_mass_kg_m3`, `mu_res_RT`, `Sres_PT_J_mol_K`, `P_Pa`, `T_K`, and `eta`

`evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)` returns `P_Pa`, `Z`, `Ares_J_mol`, `eta`, and `converged`.

`bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)` returns `P_Pa`, `y_vapor`, `rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`. Interior binary results also report `fugacity_log_residual`. Pure endpoints and one-component saturation calls are supported.

Temperatures are K, pressures Pa, molar densities mol/m³, mass densities kg/m³, energies J/mol, and entropies J/(mol K). Segment number `m` is dimensionless, `sigma_A` is in angstrom, `epsilon_K` denotes epsilon divided by Boltzmann's constant in K, and input molar masses are g/mol. `kij` is dimensionless and remains fixed in temperature derivatives.

Composition vectors must be finite, nonnegative, and sum to one within an absolute tolerance of `1e-10`. Accepted compositions are normalized to remove rounding error. Parameter vectors must have matching lengths and positive finite entries. Interaction matrices must be finite, symmetric, and have zero diagonals. Public arguments are copied; calculations do not modify them.

Temperature and input pressure must be positive. Fixed-density pressure calculations accept zero density, returning the exact ideal-gas limiting values. Negative calculated pressure can occur at a constrained homogeneous density and does not indicate a stable phase.

## Scientific conventions

The reduced residual Helmholtz energy is `a = Ares/(RT)`. Molecular number density is represented internally in molecules/angstrom³. The implementation uses:

- `R = 8.31446261815324 J/(mol K)`
- `NA = 6.02214076e23 mol⁻¹`
- `kB = R/NA J/K`
- `1 angstrom = 1e-10 m`

Pressure follows `Z = 1 + n*a_n` and `P = rho_mol*R*T*Z`. Independent composition derivatives at fixed number density give the reduced residual chemical potentials. `lnphi = mu_res_RT - log(Z)`.

The required entropy output follows the convention observable in the frozen public reference table: residual entropy relative to the ideal gas at the same temperature and density. Both reference conventions are provided:

- `Hres/(RT) = -T*a_T + Z - 1`
- `Sres_J_mol_K/R = -a - T*a_T`
- `Sres_PT_J_mol_K/R = -a - T*a_T + log(Z)`

The temperature derivative holds density, composition, and the supplied interaction matrix fixed. Consequently:

- `Hres - T*Sres_J_mol_K = Ares + RT*(Z-1)`
- `Hres - T*Sres_PT_J_mol_K = Ares + RT*(Z-1-log(Z))`

The public field labelled compressibility factor is interpreted as `Z-1`; the library returns total `Z`.

The model uses the temperature-dependent segment diameter, hard-chain reference energy, Lorentz–Berthelot combining rules, both dispersion contributions, and all universal coefficients in Gross and Sadowski's Table 1. Differentiating the complete chain Helmholtz term retains the explicit composition term missing from printed Eq. A.35. The contact-function denominator is squared as in Appendix A.7, and `C1` is a reciprocal.

Association, polar contributions, solid heat capacities, Joback ideal-gas correlations, diffusion models, and clathrate calculations are outside this implementation's scope.

## Phase selection and numerical behavior

Density searches locate pressure extrema using a grid and derivative refinement. Local derivative minimization supplements the grid near closely spaced spinodals. Bracketed Newton iterations then resolve density roots. Mechanically unstable roots are excluded.

- `"vapor"` selects the lowest-density mechanically stable root.
- `"liquid"` selects the highest-density mechanically stable root.
- `"stable"` selects the homogeneous root with minimum Gibbs energy.

When only one stable root exists, all three phase requests select that root. The stable option compares homogeneous density branches at the supplied composition; it does not perform a mixture flash or a global composition-stability analysis.

Packing fraction is restricted below `pi/(3*sqrt(2))`, following the supplied paper's close-packing limit. Density-root acceptance checks calculated pressure with relative tolerance `1e-7` and an absolute numerical floor of `1e-6 Pa`.

The bubble solver uses pure saturation solutions when available, followed by damped Newton iteration in log pressure and vapor log mole-fraction ratio. Additional starts and a fixed-pressure composition iteration with scalar pressure bracketing provide fallbacks. Parameter-based volatility estimates are used only to initialize iteration.

A successful interior bubble result has maximum component log-fugacity mismatch at most `1e-8`, normalized vapor composition, and liquid density exceeding vapor density by a relative amount greater than `1e-6`. This rejects the trivial homogeneous solution. Very near criticality, unresolved or indistinguishable phases may produce an unsuccessful result.

Invalid inputs raise `ArgumentError` or `DomainError`. Unsuccessful numerical calculations return `converged=false`, NaN required numerical outputs, and a descriptive `reason`. Failure means that the calculation was not resolved; it is not proof that a phase boundary cannot exist. Check `converged` before using outputs.

## Validation and provenance

`test/public_reference.jl` contains all 20 supplied public rows exclusively for validation. The tests compare density, total Z, Helmholtz energy, enthalpy, and the fixed-density entropy convention. Display and cross-implementation tolerances are declared in `test/runtests.jl`.

Additional tests check pressure round trips, independent density/temperature/composition derivatives, both entropy identities, weighted fugacity/Gibbs consistency, dilute and zero-density limits, component ordering, absent-component reduction, invalid inputs, Titan density branches, binary fugacity equality, and pure-endpoint saturation.

Scientific sources supplied with the task:

- Gross, J. and Sadowski, G. (2001), “Perturbed-Chain SAFT: An Equation of State Based on a Perturbation Theory for Chain Molecules,” Industrial & Engineering Chemistry Research 40, 1244–1260. DOI: 10.1021/ie0003887.
- Daniel Cordier's supplied PC-SAFT Titan Fortran 2008 implementation and documentation.
- Cordier et al. (2021), “Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers,” and the supplied frozen component, interaction, and EgiChem reference tables.

The implementation is parameterized; public identifiers and reference rows do not enter scientific calculations.

Finalization note: discovery is defined by `submission.toml`, with entry file `src/TitanPCSAFT.jl`. A reasoning-based contract and scientific consistency review was performed. No compiler, tools, or self-tests were executed during this frozen attempt; the included self-tests remain for post-freeze runner execution.
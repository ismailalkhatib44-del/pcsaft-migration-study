# PCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one or two components, following Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, Table 1 and Appendix A. Only Julia standard libraries are required.

The interoperability manifest is `submission.toml`; its entry file is `src/PCSAFT.jl`, module `PCSAFT`.

## Usage

Start Julia with `julia --project=.` and load the package:

    using PCSAFT
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.5, 0.5]

    state = evaluate_state(298.15, 2.0e6, x, m, sigma, epsilon,
                           mass, kij, "stable")
    pressure = evaluate_pressure(298.15, 822.0, x, m, sigma, epsilon, kij)
    bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

Alternatively, include `src/PCSAFT.jl` and use `.PCSAFT`. No installation or network access is necessary.

All public functions return named tuples. Check `converged` before using a result. Invalid inputs raise descriptive errors; unsuccessful phase calculations return `converged=false` with a message.

## Units and conventions

- Temperature: K; pressure: Pa; molar density: mol/m³.
- Segment number `m`: dimensionless; `sigma_A`: angstrom; `epsilon_K`: epsilon divided by Boltzmann's constant, in K.
- Input molar mass: g/mol. Optional returned mass density: kg/m³.
- Energies: J/mol; entropies: J/(mol K).
- `R = 8.31446261815324 J/(mol K)` and `N_A = 6.02214076e23 mol⁻¹`. Their ratio is Boltzmann's constant, `1.380649e-23 J/K`.
- Internal number density is `rho_mol_m3 * N_A * 1e-30`, in Å⁻³.
- Compositions must be finite, nonnegative, and sum to one within `1e-8`; only rounding-scale discrepancies are normalized.
- `kij` is finite, symmetric, temperature independent, and has a zero diagonal. Zero epsilon is permitted as a hard-chain limiting case.
- Returned `Z` is total compressibility, including the ideal contribution of one.

Writing `a = Ares/(RT)`, derivatives are at fixed molar density and composition:

    Ares = R*T*a
    Ures = -R*T^2*da/dT
    Hres = Ures + R*T*(Z - 1)
    Sres = R*(-a - T*da/dT)

`Sres_J_mol_K` uses the ideal reference at the same temperature and density, consistent with the supplied public entropy values. `Sres_TP_J_mol_K` provides the ideal reference at the same temperature and pressure:

    Sres_TP = Sres + R*log(Z)
    Gres = Hres - T*Sres_TP

Fugacity coefficients use the usual same-temperature, same-pressure ideal-gas reference. Both `lnphi` and `phi` are returned.

## Numerical methods and scope

The Helmholtz energy and pressure use the hard-chain and dispersion expressions of Appendix A. Moment-ratio formulas and `log1p` retain the zero-density limit. Temperature and composition derivatives use complex-step differentiation of the implemented Helmholtz energy. Differentiating the complete chain expression includes its explicit composition dependence.

Density calculations locate spinodals on logarithmic and uniform packing-fraction grids, refine them by bisection, and solve within mechanically stable intervals. `"vapor"` selects the lowest stable density, `"liquid"` the highest, and `"stable"` the minimum homogeneous Gibbs energy at the specified composition. When only one stable root exists, all three selectors return it. This selection is not a global mixture stability or flash calculation.

Binary bubble calculations simultaneously solve pressure equality and both chemical-potential equalities in logarithmic density and composition coordinates. Newton iterations use finite-difference Jacobians, line searches, damped least-squares fallback directions, and deterministic parameter-based restarts. Returned solutions must have positive pressure, distinct densities, small equilibrium residuals, and the appropriate stable liquid and vapor roots. Pure-component endpoints are supported through a saturation-pressure bracket.

The fluid domain is restricted to packing fractions below `pi/(3*sqrt(2))`. Association, polar contributions, solid phases, liquid-liquid equilibrium, and general multiphase flashes are outside scope. Very narrow near-critical stability intervals may escape the finite spinodal search, and nonlinear bubble convergence is not guaranteed for every valid parameter set. Failure is reported rather than substituted with a reference value.

All EOS calculations use supplied parameters. Component names, case identifiers, and public reference values are absent from the implementation.

## Tests and delivery note

Run the included tests with:

    julia --project=. test/runtests.jl

Tests cover all 20 supplied homogeneous reference states, six fugacity references, nine bubble references, pressure inversion, Helmholtz derivative identities, chemical potentials, component-order invariance, the zero-density and hard-sphere limits, and invalid inputs.

This tool-free delivery was reviewed by reasoning only; compilation and numerical tests were not executed. The review checked unit conversions, Table 1 coefficients, density and temperature derivative identities, composition derivatives of the chain term, entropy reference conventions, phase-root selection, and rejection of trivial bubble solutions.
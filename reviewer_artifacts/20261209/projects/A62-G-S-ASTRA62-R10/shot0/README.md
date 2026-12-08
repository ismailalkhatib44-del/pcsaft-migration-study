# GrossPCSAFT

A self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation of state for pure fluids and binary mixtures. It accepts explicit component parameters and has no external dependencies.

The interoperability manifest is `submission.toml`. Its entry file is `src/GrossPCSAFT.jl`, which defines the `GrossPCSAFT` module.

## Usage

Start Julia in the project directory with `julia --project=.` and enter the following expressions.

    using GrossPCSAFT

    m = [2.0020, 3.0576]
    sigma = [3.6184, 3.7983]
    epsilon = [208.110, 236.770]
    mass = [44.0956, 86.1754]
    kij = zeros(2, 2)
    x = [0.4, 0.6]

    state = evaluate_state(548.15, 8.0e6, x, m, sigma,
                           epsilon, mass, kij, "stable")

    pressure = evaluate_pressure(548.15, state.rho_mol_m3,
                                 x, m, sigma, epsilon, kij)

    bubble = bubble_point(300.0, x, m, sigma, epsilon, mass, kij)

For a pure fluid, pass one-element vectors and a `zeros(1,1)` interaction matrix to the state or pressure function.

    methane = evaluate_state(298.15, 1.0e6, [1.0], [1.0],
                             [3.7039], [150.03], [16.0425],
                             zeros(1,1), "stable")

All functions return named tuples. Access individual properties with expressions such as `state.Z`, `state.lnphi`, `pressure.P_Pa` and `bubble.y_vapor`.

## Inputs and units

| Quantity | Convention |
| --- | --- |
| Temperature | K |
| Pressure | Pa |
| Molar density | mol/m³ |
| Mass density | kg/m³ |
| Segment count `m` | Positive, dimensionless, possibly nonintegral |
| Segment diameter `sigma_A` | Å |
| Energy `epsilon_K` | ε/k in K |
| Molar mass input | g/mol |
| Composition | Mole fractions summing to unity |
| `kij` | Symmetric dimensionless matrix with zero diagonal |
| Residual energies | J/mol |
| Residual entropy | J/(mol K) |

The implementation uses `R = 8.31446261815324 J/(mol K)`, `N_AV = 6.02214076e23 mol⁻¹`, Julia's π, and `1 Å = 10⁻¹⁰ m`. Molecular number density in Å⁻³ equals molar density times `N_AV * 1e-30`.

## Thermodynamic conventions

`Z` is the full compressibility factor `P/(rho*R*T)`. `Ares_J_mol` is the molar residual Helmholtz energy relative to the ideal gas at equal temperature and density.

The supplied public entropy values follow the equal-temperature, equal-density convention. The state function therefore returns both entropy references.

- `Sres_J_mol_K` equals `-(∂Ares/∂T)` at fixed density and composition.
- `Sres_TP_J_mol_K` equals `Sres_J_mol_K + R*log(Z)`, as in Appendix A.47–A.48 of the paper.
- `Hres_J_mol` equals `Ares_J_mol + T*Sres_J_mol_K + R*T*(Z-1)`.
- `Gres_J_mol` uses the equal-temperature, equal-pressure reference.
- `lnphi` contains natural logarithms of fugacity coefficients in input component order.

The pressure function also returns `dP_drho` at constant temperature and composition. A specified density can lie on an unstable or negative-pressure part of an isotherm.

## Numerical method

The Helmholtz kernel uses the original Fortran `PERTPAR` dispersion constants, Lorentz–Berthelot combining rules and the reciprocal compressibility correction documented in the source for equation A.11.

A small internal second-order differentiation type evaluates density, temperature and composition derivatives of the same Helmholtz expression. Binary composition derivatives follow the normalized direction `(1,-1)` and include the explicit composition dependence of the chain contribution.

The density solver searches for pressure extrema, brackets increasing branches and applies safeguarded Newton iteration. `"vapor"` selects the lowest admissible density and `"liquid"` the highest. `"stable"` minimizes homogeneous Gibbs energy among admissible roots at the specified composition. This selection does not perform a multiphase flash.

The bubble solver uses simultaneous pressure and chemical-potential equality with logarithmic densities and a vapor composition log-odds variable. It checks local stability and the outer density branches. Binary endpoints are supported. Very near critical coalescence, or when no distinct vapor-liquid solution exists, the solver can report failure.

Positive finite input quantities, matching dimensions, normalized compositions and the physical packing limit `π/(3√2)` are checked. Invalid inputs and unsuccessful numerical searches raise errors. Successful results return `converged = true`.

## Validation and delivery note

Run the included tests with `julia --project=. test/runtests.jl`.

The test suite contains the 20 supplied rounded reference states, pressure round trips, thermodynamic derivative identities, component-order invariance, density branch selection, a binary fugacity-equality check and invalid-input checks. Reference values occur only in the test suite.

The submission was reviewed algebraically against the supplied Fortran routines and Gross and Sadowski, *Industrial & Engineering Chemistry Research* **40** (2001), 1244–1260, DOI `10.1021/ie0003887`. The review covered the packing-density conversion, hard-chain contact factorization, dispersion coefficients, reciprocal correction, entropy references and coexistence Jacobian. Compilation and numerical execution were unavailable during the frozen tool-free attempt, so the included tests remain unexecuted.
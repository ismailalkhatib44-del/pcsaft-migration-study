# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for pure fluids and binary mixtures. It implements the hard-chain and dispersion equations supplied in Daniel Cordier's Titan Fortran implementation and the Gross–Sadowski universal coefficients. Association and polar contributions are outside scope.

Only Julia standard libraries are required. Julia 1.9 or later is supported.

## Usage

Start Julia with this project:

    julia --project=.

Then evaluate an explicit N2–CH4 parameterization:

    using TitanPCSAFT
    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    state = evaluate_state(298.15, 2e6, x, m, sigma, epsilon, mass, kij, "stable")
    pressure = evaluate_pressure(298.15, state.rho_mol_m3, x, m, sigma, epsilon, kij)
    bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

All functions return named tuples. Check `converged` before using a result. No species database, component identification, or reference-result lookup participates in calculations.

## Inputs and outputs

Temperature is K, pressure is Pa, molar density is mol/m3, and mass density is kg/m3. Segment diameter `sigma_A` is angstrom, segment energy `epsilon_K` is epsilon/kB in K, and the explicit molar-mass input is g/mol. Helmholtz energy and enthalpy are J/mol; entropy is J/(mol K).

Composition must be nonnegative and sum to one within 1e-8. Accepted roundoff in the sum is normalized internally. All component arrays must have matching lengths. The interaction matrix must be finite, symmetric, and have zero diagonal. Interaction parameters are constant with temperature.

The constants are R = 8.31446261815324 J/(mol K), Avogadro's constant N_A = 6.02214076e23 mol^-1, and 1 angstrom = 1e-10 m. Pressure uses rho_mol R T Z consistently.

`evaluate_state` returns the required density, Z, Ares, Hres, Sres, `lnphi`, and convergence flag. It also supplies mass density, Ures, reduced residual chemical potentials, and packing fraction. `evaluate_pressure` evaluates the equations directly at the supplied density.

## Thermodynamic conventions

With a = Ares/(RT), derivatives taken at fixed molar density and composition:

    Z = 1 + rho * (partial a / partial rho)_T,x
    Ures = -R*T^2 * (partial a / partial T)_rho,x
    Hres = Ures + R*T*(Z - 1)
    Sres = -R * (a + T*(partial a / partial T)_rho,x)

Ares and the required Sres refer to the ideal gas at the same temperature and molar density. This entropy convention matches the supplied public reference rows. The additional `Sres_TP_J_mol_K` compares entropy with the ideal gas at the same temperature and pressure and equals Sres + R*log(Z).

Residual chemical potentials are derivatives of the extensive residual Helmholtz energy. Composition derivatives use unconstrained component fractions internally, followed by the standard subtraction of their composition-weighted average. Fugacity coefficients satisfy `lnphi_i = mu_res_i/(RT) - log(Z)`.

Analytic pressure equations preserve the chain contribution and the complete density dependence of the dispersion correction. Complex-step differentiation evaluates temperature, composition, and pressure-slope derivatives without subtractive finite differences.

## Phase selection and coexistence

Pressure extrema partition each isotherm into monotonic intervals. Bracketed refinement finds density roots; only roots with positive pressure slope are retained. `"vapor"` selects the smallest density, `"liquid"` the largest, and `"stable"` the homogeneous root with the smallest residual Gibbs energy at the specified composition. When only one root exists, all selections return it. `"stable"` does not perform an overall-composition flash or a composition stability analysis.

The bubble solver simultaneously equates pressure and component fugacities, using liquid packing fraction, vapor/liquid density ratio, and vapor composition as unknowns. Damped Newton iterations use several parameter-derived and generic initial guesses. Accepted results require positive pressure, distinct densities, positive pressure slopes, and verified equilibrium residuals. Binary composition endpoints reduce to pure-fluid saturation.

Bubble failure returns `converged=false` and NaN outputs. Invalid inputs raise `ArgumentError`; unsuccessful homogeneous root searches raise a clear error. Very near critical points, extremely small coexistence pressures, or unresolved pressure extrema can prevent convergence. Density root searches stop just below packing fraction one. Fixed-density evaluation permits mechanically unstable and negative-pressure states as mathematical EOS evaluations.

## Validation and provenance

Run the supplied checks with:

    julia --project=. -e 'using Pkg; Pkg.test()'

Tests cover all 20 supplied public reference rows, density/pressure round trips, thermodynamic identities, component permutation, perturbed component parameters, the dilute limit, Titan binary coexistence, and invalid inputs. Public values are rounded, so their comparisons use corresponding numerical tolerances.

Scientific basis: Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887; and Daniel Cordier's supplied PC-SAFT Titan implementation and documentation. The migration retains its non-associating equations while replacing global database state and unbounded Newton searches. Caloric properties use fixed-density derivatives of dimensionless residual Helmholtz energy.

Finalization note: `submission.toml` identifies `src/TitanPCSAFT.jl` and module `TitanPCSAFT`. The reasoning-based self-review checked coefficient ordering, unit conversions, analytic pressure derivatives, chemical-potential conventions, caloric identities, phase selection, and coexistence acceptance criteria. Compilation and tests were not executed under the frozen tool-free envelope.
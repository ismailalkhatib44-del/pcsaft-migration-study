# TitanPCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one or two components. Only Julia standard libraries are required. Julia 1.9 or later is supported.

The evaluator manifest is `submission.toml`; its entry file is `src/TitanPCSAFT.jl`, defining module `TitanPCSAFT`.

From the project directory, start `julia --project=.` and run:

    using TitanPCSAFT

    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    liquid = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon,
                            mass, kij, "liquid")
    vapor = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon,
                           mass, kij, "vapor")
    pressure = evaluate_pressure(90.0, liquid.rho_mol_m3,
                                 x, m, sigma, epsilon, kij)
    bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

For a pure fluid, supply one-element vectors and `zeros(1, 1)` for `kij`. No compound database or name matching is used. The example parameters come from the supplied Titan database slice.

## Inputs and outputs

Temperature is K; pressure is Pa; density is mol/m³; energies are J/mol; entropy is J/(mol K). Segment diameter is explicitly supplied in angstrom. The contract's molar-mass argument is g/mol; additional mass-density outputs are kg/m³. Segment energy is epsilon/k in K, and segment count and `kij` are dimensionless.

The three manifest functions have the exact positional signatures specified by the contract. They return named tuples, including `converged=true` only after successful computation. State calculations return `lnphi`, the natural logarithms of fugacity coefficients. Component fugacity is `x[i] * exp(lnphi[i]) * P`.

Positive finite temperature, pressure, segment parameters, and molar masses are required. Fractions must be nonnegative and sum to one within 1e-8; accepted rounding drift is normalized. Interaction matrices must be symmetric with zero diagonal within 1e-12. Inputs are copied and are not modified.

Fixed-density evaluation permits zero density and returns its exact ideal-gas limit. It also permits negative EOS pressures on tensile branches. Such an evaluation is not a phase-stability assertion.

Invalid inputs raise `ArgumentError` or `DomainError`. Unsuccessful root searches or equilibrium calculations raise descriptive errors. A single homogeneous density root can be returned for either requested phase, as appropriate for a supercritical state.

## Thermodynamic conventions

The kernel implements the hard-chain and dispersion contributions in the supplied Cordier implementation, using the Gross–Sadowski universal coefficient table and mixing rules:

- `sigma_ij = (sigma_i + sigma_j)/2`
- `epsilon_ij = sqrt(epsilon_i * epsilon_j) * (1 - kij_ij)`
- `d_i = sigma_i * (1 - 0.12 * exp(-3*epsilon_i/T))`

Interactions are fixed with temperature, as specified by the explicit `kij` interface. Association and polar contributions are outside scope.

Constants are `R = 8.31446261815324 J/(mol K)`, `N_A = 6.02214076e23 mol^-1`, and one cubic angstrom equals `1e-30 m³`. The implied Boltzmann constant is `R/N_A`. The legacy implementation's rounded gas and molecular constants are replaced consistently.

Writing `a = Ares/(RT)`, the properties are:

    Z = 1 + rho * (da/drho)_T,x
    Hres = RT * (-T * (da/dT)_rho,x + Z - 1)
    Sres = -R * (a + T * (da/dT)_rho,x)
    mu_res_i/(RT) = a + Z - 1 + da/dx_i - sum(x_j * da/dx_j)
    lnphi_i = mu_res_i/(RT) - log(Z)

`Ares_J_mol` and `Sres_J_mol_K` reference the ideal gas at the same temperature, molar density, and composition. This entropy convention matches the supplied public reference table. The additional `Sres_TP_J_mol_K` uses the ideal gas at the same temperature and pressure and equals `Sres_J_mol_K + R*log(Z)`.

Temperature derivatives include the temperature dependence of effective diameters and dispersion energies. Composition derivatives hold molecular density fixed and use independent, unnormalized composition perturbations before the thermodynamic projection. They remain defined for zero mole fractions.

## Numerical behavior

The compressibility factor is analytic. Temperature and composition derivatives use complex-step differentiation of the same Helmholtz kernel. Moment-ratio expressions and `log1p` remove apparent zero-density singularities and improve dilute-state accuracy.

Density inversion brackets roots between numerically located spinodals. It searches packing fractions from zero to `1 - 1e-8` and rejects roots with nonpositive isothermal pressure slope. `"vapor"` selects the lowest-density root, `"liquid"` the highest-density root, and `"stable"` the lowest homogeneous molar Gibbs energy at the supplied composition. Stable does not perform a mixture flash or test stability against phases of different compositions.

The bubble solver enforces pressure and both chemical-potential equalities using damped Newton iteration in logarithmic densities and vapor composition odds. Initial estimates come from the parameterized EOS, including fixed-composition coexistence where available. Returned results require separated densities, positive pressure slopes, correct vapor/liquid density branches, and independently checked fugacity equality. Pure composition endpoints use saturation directly.

As with numerical phase-equilibrium searches generally, extremely close critical states, unusual parameter sets, or multiple distinct equilibrium solutions can require more specialized continuation. The implementation reports failure rather than returning an unverified solution. No global mixture-stability claim is made.

## Verification and provenance

Run the supplied checks with `julia --project=. test/runtests.jl`, or use `julia --project=. -e 'using Pkg; Pkg.test()'`.

Checks cover all twenty frozen public reference states, ideal limits, input rejection, pressure inversion, Helmholtz/pressure and entropy derivative identities, Gibbs/fugacity consistency, component permutations, pure endpoints, and Titan binary bubble fugacity equality. Reference values occur only in tests; they do not influence calculations.

This submission was prepared under the tool-free delivery envelope. Compilation and tests were not executed. Reasoning-based self-review checked coefficient transcription, SI conversion, the hard-sphere limit, derivative constraints, residual entropy convention, root selection, and rejection of trivial single-phase bubble solutions.

Scientific provenance: Daniel Cordier's supplied PC-SAFT-Titan Fortran implementation and documentation; Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887; and the supplied frozen EgiChem reference table. The legacy console library, incomplete association routine, database dependency, and empirical heat-capacity adjustments are not included.
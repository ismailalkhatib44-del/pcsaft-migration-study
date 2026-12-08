# PCSAFT

A self-contained, parameterized Julia implementation of non-associating PC-SAFT for one or two components, following Gross and Sadowski (2001), Table 1 and Appendix A. Only Julia standard libraries are used. No component database or reference-state lookup participates in calculations.

The interoperability manifest is `submission.toml`; its entry file is `src/PCSAFT.jl`, module `PCSAFT`.

Start Julia with `julia --project=.` and load with `using PCSAFT`. Alternatively, use `include("src/PCSAFT.jl"); using .PCSAFT`.

Example:

    using PCSAFT
    m = [1.0, 2.0020]
    sigma = [3.7039, 3.6184]
    epsilon = [150.03, 208.11]
    mass = [16.0425, 44.0956]
    kij = zeros(2, 2)
    x = [0.5, 0.5]

    state = evaluate_state(423.15, 2e6, x, m, sigma, epsilon,
                           mass, kij, "stable")
    if state.converged
        pressure = evaluate_pressure(423.15, state.rho_mol_m3,
                                     x, m, sigma, epsilon, kij)
        println(state)
    end

    bubble = bubble_point(250.0, x, m, sigma, epsilon, mass, kij)
    println(bubble)

Inputs use K, Pa, mol/m³, and g/mol for the explicitly named molar-mass vector. Segment diameters are in angstrom, segment numbers are dimensionless, and epsilon is epsilon/k in K. Outputs use SI, including kg/m³ for `rho_mass_kg_m3`. Compositions must be nonnegative and sum to one within 1e-8; accepted rounding is normalized. `kij` must be finite, symmetric, and have a zero diagonal.

Constants are R = 8.31446261815324 J/(mol K), N_A = 6.02214076e23 mol⁻¹, and one cubic angstrom = 1e-30 m³. Effective diameters use sigma*(1-0.12*exp(-3*epsilon/T)). Unlike segment energies use sqrt(epsilon_i*epsilon_j)*(1-kij), and unlike diameters use the arithmetic mean.

`Z` is the full compressibility factor, including the ideal contribution of one. `Ares_J_mol` is the residual Helmholtz energy at the selected density. `Hres_J_mol` includes the pressure contribution RT*(Z-1).

The supplied public entropy values use the ideal gas at the same temperature and density as reference. Accordingly, required output `Sres_J_mol_K` returns -R*(a + T*da/dT), with a = Ares/(RT). The additional `Sres_TP_J_mol_K` returns the paper's same-temperature-and-pressure residual entropy, adding R*log(Z). `Gres_J_mol = Hres_J_mol - T*Sres_TP_J_mol_K`. Fugacity is returned as `lnphi`, in component order.

Density calculations locate isotherm extrema and bracket mechanically stable roots within the segment close-packing domain. `"vapor"` selects the lowest-density root; `"liquid"` selects the highest; `"stable"` minimizes homogeneous Gibbs energy at the specified composition. This root comparison does not perform a mixture phase-stability or flash calculation.

Thermodynamic first derivatives and the Hessians needed by the bubble solver are computed by an internal forward differentiation implementation. Composition derivatives treat fractions as independent before applying the chemical-potential correction. This differentiates the complete hard-chain expression, including its explicit composition weights.

Binary bubble points enforce equal pressure and both component chemical potentials. Damped Newton iterations use analytical Jacobians and multiple initial guesses. Successful results must have separated densities, positive pressure, positive mechanical slopes, and the appropriate liquid and vapor density branches. Pure endpoints use saturation Gibbs equality. The lowest pressure among successful starts is returned.

Invalid inputs raise clear errors. Failed density or equilibrium searches return `converged=false` with NaN outputs and a reason. Inspect this flag before using results. Very near criticality, extremely small vapor pressures, or unusual parameters can defeat the finite numerical search; failure is reported rather than substituted with a homogeneous solution. Association, polar contributions, liquid-liquid equilibria, and ideal-gas caloric properties are outside scope.

Run the included checks with:

    using Pkg
    Pkg.test()

The tests cover all 20 supplied rounded public states, pressure consistency, independent density differentiation, component permutation, the vacuum limit, caloric and fugacity identities, pure-endpoint and binary bubble equilibrium, and invalid inputs. Reference fixtures appear only in the tests.

Finalization note: a reasoning-based self-review checked units, Table 1 coefficients, density limits, composition derivatives, the sign of dC1/deta, entropy reference conventions, bubble Jacobians, and manifest/interface agreement. No tools were used, and compilation and tests were not executed during this frozen attempt.
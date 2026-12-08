# TitanPCSAFT

A self-contained Julia implementation of the non-associating PC-SAFT equations in Daniel Cordier's supplied Titan Fortran source. Only Julia standard libraries are required. Association, polar contributions, solid properties, and empirical ideal-gas heat-capacity fits are outside this project's scope.

The interoperability manifest is `submission.toml`; its entry file is `src/TitanPCSAFT.jl`, defining module `TitanPCSAFT`. Julia 1.9 or newer is required.

From this directory, start `julia --project=.` and use:

    using TitanPCSAFT

    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    masses = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    s = evaluate_state(298.15, 2e6, [0.5, 0.5],
                       m, sigma, epsilon, masses, kij, "stable")
    @show s.rho_mol_m3 s.Z s.lnphi
    @show s.Ares_J_mol s.Hres_J_mol s.Sres_J_mol_K

    p = evaluate_pressure(298.15, s.rho_mol_m3, [0.5, 0.5],
                          m, sigma, epsilon, kij)
    @show p.P_Pa

    b = bubble_point(110.0, [0.2, 0.8],
                     m, sigma, epsilon, masses, kij)
    @show b.P_Pa b.y_vapor
    @show b.rho_liquid_mol_m3 b.rho_vapor_mol_m3

For a pure fluid, supply length-one vectors and a `zeros(1,1)` interaction matrix. The homogeneous implementation also accepts larger component vectors; the bubble interface specifically requires two components. Names and public case identifiers never enter the model.

Inputs follow the frozen interface: temperature in K, pressure in Pa, molar density in mol/m³, segment diameter in angstrom, energy divided by Boltzmann's constant in K, and molar mass in g/mol. The mass-density output is kg/m³. Returned energy and entropy units are J/mol and J/(mol K). Mole fractions must sum to one within 1e-8; only that rounding discrepancy is normalized. Interaction matrices must be symmetric with zero diagonal within 1e-12.

The constants are R = 8.31446261815324 J/(mol K), NA = 6.02214076e23 mol⁻¹, and 1 angstrom = 1e-10 m. These imply kB = R/NA = 1.380649e-23 J/K. Unlike the legacy source, the gas constant and density conversion are mutually consistent.

Thermodynamic conventions, with a = Ares/(RT):

- Z = 1 + rho*(∂a/∂rho) at fixed T and composition.
- Ares = RT*a, relative to an ideal gas at the same T and density.
- Hres = RT*[Z - 1 - T*(∂a/∂T) at fixed density and composition].
- Sres = -R*[a + T*(∂a/∂T) at fixed density and composition].
- lnphi_i = mu_i^res/(RT) - ln(Z).

The required `Sres_J_mol_K` therefore references the same T and density, matching the supplied public table. It satisfies Hres = Ares + T*Sres + RT*(Z-1). The additional `Sres_at_P_J_mol_K` adds R*ln(Z) and instead references the ideal gas at the same T and pressure. All temperature derivatives hold the explicitly supplied kij constant.

The hard-chain and dispersion equations, combining rules, and universal coefficients follow the supplied Titan implementation of Gross and Sadowski (2001), Ind. Eng. Chem. Res. 40, 1244–1260, DOI 10.1021/ie0003887. The squared contact-function denominator and complete chain composition derivative are retained. Temperature and composition derivatives use complex-step differentiation of the analytic Helmholtz expression. The pressure expression is analytic and contains no numerical density derivative.

Pressure inversion first locates mechanical spinodals, then brackets roots on increasing-pressure branches. `"vapor"` selects the lowest-density root and `"liquid"` the highest; either selects the sole root when only one exists. `"stable"` selects the lowest homogeneous Gibbs energy at the specified composition. It does not perform a mixture flash or establish global stability against composition changes.

The bubble solver simultaneously enforces equal pressure and both component chemical potentials using damped Newton steps in logarithmic densities and a vapor-composition log ratio. Multiple initial guesses are derived from the EOS. It rejects coincident-density solutions and mechanically unstable phases. Exact binary composition endpoints use pure saturation. A successful solution is a vapor-liquid coexistence solution; no global liquid-liquid stability analysis is performed.

Invalid inputs raise clear exceptions. Failed numerical calculations or absent coexistence raise `ConvergenceError`. Successful interfaces return `converged=true`. A fixed-density pressure evaluation may return negative pressure: it evaluates the homogeneous EOS without asserting mechanical stability. Zero density returns the analytic ideal-gas limit. Bubble calculations close to a critical point can fail because the two phases become indistinguishable.

Run the supplied checks with:

    julia --project=. test/runtests.jl

The tests cover all 20 supplied rounded public rows, pressure inversion, Helmholtz/pressure consistency, fugacity identities, dilute limits, invalid inputs, endpoint compositions, and binary coexistence. Reference values are confined to tests.

Self-review performed for this frozen delivery: equation transcription, coefficient order, units, fixed-density temperature derivatives, entropy reference, independent composition derivatives, branch selection, and rejection of trivial coexistence were checked by reasoning. No tools were used; compilation and numerical tests were not executed during this attempt.
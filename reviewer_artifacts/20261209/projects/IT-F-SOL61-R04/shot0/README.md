# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for explicit one- and two-component parameter sets. Only the Julia standard library is used.

Load with `julia --project=.` and `using TitanPCSAFT`, or directly:
    
    include("src/TitanPCSAFT.jl")
    using .TitanPCSAFT

Example using the supplied Titan nitrogen/methane parameters:

    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.2, 0.8]

    liquid = evaluate_state(90.0, 150000.0, x, m, sigma,
                            epsilon, mass, kij, "liquid")
    vapor = evaluate_state(90.0, 150000.0, x, m, sigma,
                           epsilon, mass, kij, "vapor")
    fixed = evaluate_pressure(90.0, liquid.rho_mol_m3,
                              x, m, sigma, epsilon, kij)
    bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

Check `converged` before using a result. Bubble failures return NaN pressure and densities, `converged=false`, and a reason. Invalid inputs and unsuccessful homogeneous root searches raise clear exceptions. Inputs are copied and never modified.

All external quantities use SI, except segment diameter in angstrom and the explicitly named molar-mass input in g/mol. Density is molecular molar density, not segment density. `Z` includes the ideal contribution of one. Fugacity coefficients are returned as `lnphi`, with `f_i = x_i P exp(lnphi_i)`.

Constants are `R = 8.31446261815324 J/(mol K)` and exact `NA = 6.02214076e23 mol^-1`; the implied Boltzmann constant is `R/NA`. One angstrom is `1e-10 m`. Internally, molecular number density uses angstrom^-3.

For reduced residual Helmholtz energy `a = Ares/(RT)`, temperature derivatives are taken at fixed molecular density and composition:

    Ares = R*T*a
    Hres = R*T*(-T*da/dT + Z - 1)
    Sres = R*(-T*da/dT - a)

`Sres_J_mol_K` follows the supplied public table: the ideal-gas comparison uses the same density and temperature. The additional `Sres_PT_J_mol_K = Sres_J_mol_K + R*log(Z)` compares with an ideal gas at the same pressure and temperature, following Gross and Sadowski A.47–A.48. These entropy conventions are distinct.

The hard-chain and dispersion equations and universal constants follow Gross and Sadowski, *Industrial & Engineering Chemistry Research* 40 (2001), 1244–1260, DOI 10.1021/ie0003887. The migration also draws on Daniel Cordier's supplied Titan Fortran implementation and Cordier et al. (2021), “Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers.”

The implementation retains the squared denominator in the contact distribution function and the explicit derivative of the chain logarithm. Analytical pressure and complex-step Helmholtz derivatives share a single thermodynamic model. Temperature-dependent effective diameters are differentiated at fixed density; the legacy constant-pressure enthalpy differentiation is corrected. No component database, empirical heat-capacity adjustment, association term, polar term, or case-specific lookup is used.

Density roots are bracketed on mechanically stable intervals separated by spinodals. `"vapor"` chooses the lowest stable density, `"liquid"` the highest, and `"stable"` the lowest homogeneous Gibbs energy. A single root serves both branch requests. This homogeneous selection does not perform a mixture flash or a global composition-stability calculation.

Bubble points solve equal pressure and both component chemical potentials using damped Newton iterations and several deterministic initial guesses. Solutions must have distinct densities, positive mechanical slopes, and the requested outer density branches. A supercritical state or a coexistence point too close to the critical limit may return failure. The packing fraction must remain below `pi/(3sqrt(2))`.

Run supplied tests with:

    julia --project=. test/runtests.jl

Tests cover all 20 supplied public states, pressure inversion, thermodynamic identities, component permutation, ideal-gas limits, invalid inputs, and binary fugacity equality. Public rows appear only in tests.

Finalization: `submission.toml` identifies `src/TitanPCSAFT.jl` and module `TitanPCSAFT`. A reasoning-based review checked equations, units, derivative constraints, entropy conventions, root selection, and failure handling. Tests are supplied but were not executed during this frozen tool-free attempt.
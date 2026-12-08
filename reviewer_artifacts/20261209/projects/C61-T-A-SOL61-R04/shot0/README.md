# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT with explicit component parameters. It implements the Gross–Sadowski hard-chain and dispersion terms, Lorentz–Berthelot mixing, density roots, fugacity coefficients, residual caloric properties, and binary bubble points. Association and polar contributions are outside scope.

Load with `julia --project=.` and `using TitanPCSAFT`. No package installation or external database is needed. Alternatively, include `src/TitanPCSAFT.jl` and use `.TitanPCSAFT`.

All component vectors have the same order. Supply temperature in K, pressure in Pa, density in mol/m³, segment diameter in angstrom, energy parameter epsilon/k in K, and molar mass in g/mol. Mole fractions must be nonnegative and sum to one; discrepancies within 1e-10 are normalized. Interaction matrices must be finite, symmetric, and have zero diagonal. Inputs are copied.

Example:

    using TitanPCSAFT
    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    masses = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    s = evaluate_state(298.15, 2e6, x, m, sigma, epsilon,
                       masses, kij, "stable")
    p = evaluate_pressure(298.15, s.rho_mol_m3, x, m,
                          sigma, epsilon, kij)
    b = bubble_point(110.0, x, m, sigma, epsilon, masses, kij)
    @assert s.converged && p.converged && b.converged

The three required interfaces are specified in `submission.toml`. Their results are named tuples. State results include both `phi` and `lnphi`, mass density, packing fraction, residual chemical potentials divided by RT, pressure residual, and all mechanically stable density roots.

`"vapor"` selects the lowest mechanically stable density root; `"liquid"` selects the highest. `"stable"` selects the minimum homogeneous Gibbs energy among those roots. With one root, all three selections coincide. This selection does not compute phase splitting of an unstable mixture.

Ares is the molar residual Helmholtz energy relative to an ideal gas at equal temperature and density. Hres is residual molar enthalpy. To match the supplied public reference table, `Sres_J_mol_K` is residual entropy at equal temperature and density: minus the temperature derivative of Ares at fixed density. `Sres_PT_J_mol_K` supplies the equal-temperature-and-pressure convention of Gross Appendix A.47–A.48, adding R log(Z). Consequently:

    Hres = Ares + T*Sres + R*T*(Z-1)
    Gres = Hres - T*Sres_PT

Z includes the ideal contribution of one. The public reference's displayed compressibility field is Z−1.

The gas constant is exactly 8.31446261815324 J/(mol K). Avogadro's constant is 6.02214076e23 mol⁻¹. One angstrom is 1e-10 m; the consistent Boltzmann constant is R/Avogadro's constant. Interaction parameters are temperature independent.

Pressure is evaluated analytically from density derivatives of the Helmholtz expression. A small internal forward differentiation type obtains temperature and unconstrained composition derivatives from that same expression. This retains the direct derivative of the chain bonding term that is omitted from printed equation A.35. It also retains the squared contact-function denominator and the negative sign in dC1/deta.

Density searches locate mechanical spinodals and refine pressure roots with safeguarded Newton iterations. Bubble calculations solve log-fugacity equality using log pressure and a vapor-composition logit, with damping and additional starts. Pure binary endpoints use a saturation calculation. A successful bubble result has normalized vapor composition, distinct positive densities, small pressure residuals, and small fugacity residuals.

Invalid arguments raise clear errors. Failure to find a homogeneous density root raises an error. An unsuccessful bubble calculation returns `converged=false`, NaN result fields, and a reason. Fixed-density pressure can be negative on a homogeneous EOS branch; this is a calculated pressure, not an equilibrium claim. Packing fractions must lie below pi/(3sqrt(2)). Finite spinodal sampling and the imposed distinct-phase criterion can limit calculations extremely close to critical points; inspect convergence and residuals.

Run the included checks with `julia --project=. test/runtests.jl`, or `julia --project=. -e 'using Pkg; Pkg.test()'`. They cover the 20 supplied public states, six fugacity examples, nine bubble examples, density/pressure consistency, Helmholtz differentiation, component-order invariance, ideal limits, and invalid inputs.

Frozen delivery note: the manifest is `submission.toml`, and the entry file is `src/TitanPCSAFT.jl`. A reasoning-based self-review checked equations, derivative constraints, units, entropy conventions, root selection, bubble residuals, and Julia dispatch. Compilation and tests were not executed in the tool-free delivery environment.

Scientific sources: Gross and Sadowski (2001), Ind. Eng. Chem. Res. 40, 1244–1260, DOI 10.1021/ie0003887; Daniel Cordier's supplied PC-SAFT-Titan Fortran implementation; and Cordier et al. (2021), “Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers.” Parameter values in the example are the supplied Titan fixture.
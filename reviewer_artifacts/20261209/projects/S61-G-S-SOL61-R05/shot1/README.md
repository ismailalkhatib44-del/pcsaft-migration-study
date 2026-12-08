PCSAFT implements the non-associating Gross–Sadowski 2001 equation of state for one or two components. It uses explicit parameters and Julia standard libraries only.

The discovery manifest is submission.toml. Its entry file is src/PCSAFT.jl and module is PCSAFT.

Load and evaluate a methane–propane mixture:

    using PCSAFT
    m = [1.0000, 2.0020]
    sigma_A = [3.7039, 3.6184]
    epsilon_K = [150.030, 208.110]
    molar_mass_g_mol = [16.0425, 44.0956]
    kij = zeros(2, 2)
    x = [0.5, 0.5]

    s = evaluate_state(423.15, 8.0e6, x, m, sigma_A, epsilon_K,
                       molar_mass_g_mol, kij, "stable")
    s.converged || error("State calculation failed")
    s.rho_mol_m3, s.Z, s.lnphi
    s.Ares_J_mol, s.Hres_J_mol, s.Sres_J_mol_K

    q = evaluate_pressure(423.15, s.rho_mol_m3, x, m, sigma_A,
                          epsilon_K, kij)

For a binary propane–hexane bubble point:

    b = bubble_point(250.0, [0.5, 0.5], [2.0020, 3.0576],
                     [3.6184, 3.7983], [208.110, 236.770],
                     [44.0956, 86.1754], zeros(2, 2))
    b.converged || error(b.reason)
    b.P_Pa, b.y_vapor
    b.rho_liquid_mol_m3, b.rho_vapor_mol_m3

Use Julia 1.9 or newer. From the project directory, start Julia with --project=. or activate this directory with Julia's Pkg standard library. Run the supplied checks with:

    using Pkg
    Pkg.test()

All external quantities use K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). Component diameters sigma_A are in angstrom, epsilon_K denotes epsilon/k in K, and the explicit molar-mass input is in g/mol. Component vectors must follow the same order. Compositions must be nonnegative and sum to one within 1e-8; accepted rounding differences are normalized. kij must be finite, symmetric, and have zero diagonal. Segment number, diameter, energy parameter, and molar mass must be positive.

Constants are R = 8.31446261815324 J/(mol K), exact SI Avogadro constant 6.02214076e23 mol⁻¹, and k = R/NA. Internal molecular density uses Å⁻³, with 1 Å³ = 1e-30 m³. Full-precision dispersion constants are retained from the supplied Fortran source.

Z is the total compressibility factor, including the ideal contribution of one. The supplied EgiChem display reports Z minus one. Ares is residual molar Helmholtz energy relative to an ideal gas at the same temperature and density. Hres follows Appendix A.46.

Sres_J_mol_K uses the ideal gas at the same temperature and density, matching the supplied public entropy values. For reduced Helmholtz energy a = Ares/(RT), it is Sres = -R(a + T da/dT), with the derivative at fixed density and composition. The disclosed entropy discrepancies are accounted for, within reference rounding, by the conversion term R ln(Z). The repair removes that term from the required entropy output.

The additional Sres_PT_J_mol_K field retains the entropy relative to the ideal gas at the same temperature and pressure: Sres_PT = Sres + R ln(Z), following Appendix A.47–A.48. Gres follows Appendix A.50 and satisfies Gres = Hres - T Sres_PT. Equivalently, Hres - T Sres = Ares + RT(Z - 1). Fugacity coefficients are returned as natural logarithms; obtain phi with exp.(s.lnphi).

The implementation evaluates one residual Helmholtz expression and differentiates it with internal forward differentiation. Pressure, caloric properties, composition derivatives, and mechanical stability therefore use consistent derivatives. The inverse missing from printed equation A.11 is included. The complete composition derivative includes the direct derivative of the chain composition prefactor. The hard-sphere expression is rearranged to retain a differentiable zero-density limit.

Density calculations locate spinodals and solve pressure on the resulting monotonic intervals. "vapor" selects the lowest mechanically stable root; "liquid" selects the highest. If only one such root exists, both return it. "stable" selects the minimum Gibbs energy among homogeneous roots at the specified composition. This selection does not perform a mixture flash or global composition stability analysis.

Bubble calculations solve pressure equality and both component fugacity equalities with damped Newton iterations and multiple initial conditions. Pure fluids and binary endpoint compositions use Gibbs-energy equality between distinct density roots. Successful binary solutions require positive pressure, positive mechanical stability, and liquid density at least 0.1% above vapor density. Extremely near-critical solutions below this distinction threshold are reported unsuccessful. The bubble calculation addresses VLE; it does not certify global stability against an additional liquid phase.

Invalid inputs raise clear exceptions. Fixed-density calculations reject packing fractions at or above pi/(3 sqrt(2)). Unresolved state or bubble calculations return converged=false with an explanatory reason and unavailable scalar results as NaN. Always check converged before using results.

The supplied tests cover all 20 public rows, thermodynamic derivative identities, both entropy conventions, Gibbs/fugacity consistency, dilute and zero-density limits, component permutation, endpoint compositions, distinct density branches, and bubble equilibrium. The repair changes the entropy convention, exposes the pressure-reference entropy explicitly, and updates the corresponding documentation and identity checks. Equations and the disclosed failures were checked by reasoning against the supplied packet. No tools, compilation, or tests were run during this frozen repair.
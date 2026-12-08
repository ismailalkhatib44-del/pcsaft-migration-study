# PCSAFT

A self-contained Julia implementation of non-associating Gross–Sadowski PC-SAFT for one or two components. Production code uses Julia Base only. Calculations use explicit parameters, without a compound database or external thermodynamic solver.

The manifest is `submission.toml`; its entry file is `src/PCSAFT.jl`, module `PCSAFT`.

## Usage

From the project directory:

    julia --project=. examples/basic.jl

Or evaluate a methane state:

    using PCSAFT
    state = evaluate_state(
        298.15, 1e6, [1.0], [1.0], [3.7039], [150.03],
        [16.0425], zeros(1, 1), "stable",
    )

The required interfaces are:

    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Inputs use K, Pa, and mol/m³. Segment diameter is in angstrom, energy parameter is epsilon/k in K, and molar mass is in g/mol. Component vectors must share their ordering. Mole fractions must be finite, nonnegative, and sum to one; roundoff within 1e-10 is normalized. The interaction matrix must be finite, symmetric, and have zero diagonal.

State results contain molar and mass density, total `Z`, residual A/H/S/G, `lnphi`, and `converged`. Obtain fugacity coefficients with `exp.(state.lnphi)`. Energies are J/mol and entropy is J/(mol K). Inspect `converged` before using results.

## Scientific conventions and entropy repair

Constants are R = 8.31446261815324 J/(mol K), Avogadro's constant = 6.02214076e23 mol⁻¹, and kB = R/NA. Internal number density is molecules/angstrom³; externally returned density is mol/m³.

The implementation follows Gross and Sadowski, Industrial & Engineering Chemistry Research 2001, 40, 1244–1260, DOI 10.1021/ie0003887, Appendix A, and the supplied PERTPAR coefficients. It uses temperature-dependent diameters, Lorentz–Berthelot combining rules, and the reciprocal correction to the printed expanded equation A.11.

One residual Helmholtz expression supplies density, composition, and temperature derivatives through an internal differentiation type. Density derivatives include second order for pressure inversion. Production thermodynamic properties use no finite-difference derivatives.

The disclosed entropy failures identify a reference-convention mismatch. The supplied public entropy values correspond, within their displayed precision, to the ideal-gas reference at the same temperature and density. Equation A.47 relates that entropy to the reference at the same temperature and pressure by adding R log(Z).

The repaired required field `Sres_J_mol_K` therefore returns the entropy at the same T and density as the ideal-gas reference. The additional field `Sres_PT_J_mol_K` retains the entropy at the same T and P. With a = Ares/(RT) and its temperature derivative taken at fixed density and composition:

    Ares = R T a
    Hres/(RT) = -T da/dT + Z - 1
    Sres_J_mol_K/R = -T da/dT - a
    Sres_PT_J_mol_K = Sres_J_mol_K + R log(Z)
    Gres/(RT) = a + Z - 1 - log(Z)
    Gres = Hres - T Sres_PT_J_mol_K
    Hres - T Sres_J_mol_K = Ares + RT (Z - 1)

Ares uses the ideal-gas reference at the same T and density. Hres uses the ideal-gas enthalpy at T, which is independent of ideal-gas pressure. Gres and fugacity coefficients use the reference at the same T and P. The entropy output repair leaves the Helmholtz expression, temperature derivatives, enthalpy, Gibbs energy, fugacity coefficients, and solvers unchanged.

Composition differentiation holds the other mole fractions independently fixed before applying equation A.33, including at zero-concentration endpoints. The public field displayed as “compressibility factor” is Z minus one.

## Solvers and failure behavior

Pressure extrema divide each isotherm into monotone intervals. Safeguarded Newton/bisection locates density roots; negative-stiffness roots are excluded. Vapor selects the lowest density, liquid the highest, and stable selects the smallest homogeneous Gibbs energy. A single available root serves both vapor and liquid requests.

For mixtures, stable means stability among homogeneous density roots at the supplied composition. It does not perform a global composition stability analysis or a flash calculation.

Binary bubble calculations solve vapor fugacity ratios and bracket pressure using component fugacity equality. They require distinct liquid and vapor densities. Pure endpoints perform saturation calculations. Homogeneous solutions, supercritical pure endpoints, and unresolved critical equilibria return `converged=false`.

Invalid inputs raise clear argument or domain errors. Failed iterative calculations return `converged=false` and a reason. Fixed-density pressure can be negative on an unstable branch; it is an EOS evaluation. Packing fractions at or above pi/(3 sqrt(2)) are rejected.

Finite precision and finite bracketing resolution limit calculations extremely close to critical degeneracy or at vanishing saturation pressures. These cases may return failure. Association, polar contributions, heat capacities, and general multiphase flashes are outside scope.

## Verification

Run the supplied tests with:

    julia --project=. -e 'using Pkg; Pkg.test()'

Tests cover input validation, zero density, all 20 supplied public density/Z/A/H/S rows, pressure inversion, both entropy reference identities, Gibbs and fugacity identities, independent finite-difference derivative checks, binary bubble fugacity equality, pure saturation, and a supercritical endpoint. Public reference rows occur only in tests.

This repair was reviewed algebraically against equations A.47–A.50 and the disclosed entropy discrepancies. No tools, compiler, or tests were executed during this tool-free repair; execution is deferred to the runner.
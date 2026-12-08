# PCSAFT

A self-contained Julia implementation of non-associating Gross–Sadowski PC-SAFT for one or two components. Production code uses Julia Base only. All calculations use explicit parameters; there is no compound database, external solver, or reference-result lookup.

The interoperability manifest is `submission.toml`; its entry file is `src/PCSAFT.jl`, module `PCSAFT`.

## Usage

From the project directory:

    julia --project=. examples/basic.jl

Or load the package and evaluate a methane state:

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

Inputs use K, Pa, and mol/m³. Segment diameter is explicitly in angstrom, energy parameter is epsilon/k in K, and molar mass is in g/mol. Component vectors must share their ordering. Mole fractions must be finite, nonnegative, and sum to one; only roundoff within 1e-10 is normalized. The interaction matrix must be finite, symmetric, and have zero diagonal.

State results contain molar and mass density, total `Z`, residual A/H/S/G, `lnphi`, and `converged`. Obtain fugacity coefficients with `exp.(state.lnphi)`. Energies are J/mol and entropy is J/(mol K). Inspect `converged` before using results.

## Scientific conventions

Constants are R = 8.31446261815324 J/(mol K), Avogadro's constant = 6.02214076e23 mol⁻¹, and kB = R/NA. Internal number density is molecules/angstrom³; externally returned density is mol/m³.

The implementation follows Gross and Sadowski, Industrial & Engineering Chemistry Research 2001, 40, 1244–1260, DOI 10.1021/ie0003887, Appendix A, and the supplied PERTPAR coefficients. It uses temperature-dependent diameters, Lorentz–Berthelot combining rules, and the reciprocal correction to the printed expanded equation A.11.

One residual Helmholtz expression supplies density, composition, and temperature derivatives through an internal differentiation type. Density derivatives include second order for pressure inversion. There are no finite-difference derivatives in production thermodynamic properties.

Ares is the residual Helmholtz energy relative to the ideal gas at the same temperature and density. Hres, Sres, and Gres use the ideal-gas reference at the same temperature and pressure:

    Hres/(RT) = -T dares/dT + Z - 1
    Sres/R = -T dares/dT - ares + log(Z)
    Gres/(RT) = ares + Z - 1 - log(Z)

Temperature differentiation holds number density and composition fixed. Composition differentiation holds the other mole fractions independently fixed before applying equation A.33, including at zero-concentration endpoints.

The supplied public entropy column is inconsistent with these identities and its own A/H/Z columns. For example, PUB-01 implies Sres approximately -0.2023 J/(mol K), whereas the table reports -0.1768. This project retains the paper's thermodynamic definitions. Public tests compare density, total Z, A, and H; entropy is checked through thermodynamic identities. The public field displayed as “compressibility factor” is Z minus one.

## Solvers and failure behavior

Pressure extrema divide each isotherm into monotone intervals. Safeguarded Newton/bisection locates density roots; negative-stiffness roots are excluded. Vapor selects the lowest density, liquid the highest, and stable selects the smallest homogeneous Gibbs energy. A single available root serves both vapor and liquid requests.

For mixtures, stable means stability among homogeneous density roots at the supplied composition. It does not perform a global composition stability analysis or a flash calculation.

Binary bubble calculations solve vapor fugacity ratios and bracket pressure using component fugacity equality. They require distinct liquid and vapor densities. Pure endpoints perform saturation calculations. Homogeneous solutions, supercritical pure endpoints, and unresolved critical equilibria return `converged=false`.

Invalid inputs raise clear argument or domain errors. Failed iterative calculations return `converged=false` and a reason. Fixed-density pressure can legitimately be negative on an unstable branch; it is an EOS evaluation, not a phase selection. Packing fractions at or above pi/(3 sqrt(2)) are rejected.

Finite precision and finite bracketing resolution limit calculations extremely close to critical degeneracy or at vanishing saturation pressures. These cases may return failure rather than a claimed equilibrium. Association, polar contributions, heat capacities, and general multiphase flashes are outside scope.

## Verification

Run the supplied tests with:

    julia --project=. -e 'using Pkg; Pkg.test()'

Tests cover input validation, zero density, all 20 supplied public density/Z/A/H rows, pressure inversion, Gibbs and fugacity identities, independent finite-difference derivative checks, binary bubble fugacity equality, pure saturation, and a supercritical endpoint.

This frozen submission received reasoning-based review of equations, units, differentiation, phase selection, endpoint behavior, and Julia interfaces. No tools, compiler, or tests were executed during this attempt; execution is deferred to the runner.
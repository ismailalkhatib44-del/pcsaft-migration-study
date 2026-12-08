# PCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one or two components, based on Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887. Only Julia standard libraries are needed; the implementation itself has no package dependencies.

## Loading and usage

From the project root, start Julia with `julia --project=.` and run:

    using PCSAFT
    x = [1.0]
    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    mass = [16.0425]
    kij = zeros(1, 1)

    state = evaluate_state(298.15, 1.0e7, x, m, sigma, epsilon,
                           mass, kij, "stable")
    pressure = evaluate_pressure(298.15, state.rho_mol_m3,
                                 x, m, sigma, epsilon, kij)

A binary bubble-point example is:

    x = [0.4, 0.6]
    m = [2.0020, 3.0576]
    sigma = [3.6184, 3.7983]
    epsilon = [208.11, 236.77]
    mass = [44.0956, 86.1754]
    kij = zeros(2, 2)
    bubble = bubble_point(330.0, x, m, sigma, epsilon, mass, kij)

The entry file can also be included directly:

    include("src/PCSAFT.jl")
    using .PCSAFT

All three interfaces return named tuples. Check `converged` before using results. Unsuccessful state searches and bubble calculations return `converged=false`, a diagnostic message, and NaN result fields. Invalid inputs throw clear errors.

## Inputs and units

Temperature is K, pressure Pa, molar density mol/m³, molar mass g/mol, segment count dimensionless, and segment energy `epsilon_K = epsilon/k` in K. Segment diameter `sigma_A` is in angstrom. Returned mass density is kg/m³; energies are J/mol and entropies J/(mol K).

Composition vectors must contain finite nonnegative entries and sum to one within 1e-8; accepted roundoff is normalized. Parameter vectors must have matching lengths of one or two. Positive finite segment counts are supported, including values below one. Diameters, energies, and molar masses must be positive and finite. `kij` must be finite, symmetric, and have zero diagonal. No compound-name lookup occurs in the implementation.

Constants are `R = 8.31446261815324 J/(mol K)` and `N_A = 6.02214076e23 mol^-1`. Internal molecular density is in angstrom^-3, using `rho_number = rho_mol_m3 * N_A * 1e-30`. The implied Boltzmann constant is `R/N_A`.

## Thermodynamic conventions

`Z` is the full compressibility factor, `P/(rho*R*T)`. The public reference field originally displayed as compressibility is `Z-1`; the retained test table contains the full Z.

Let `a = Ares/(R*T)` and let `a_T` be its temperature derivative at fixed molar density and composition:

- `Ares_J_mol = R*T*a`, with the ideal gas at the same T and density as reference.
- `Hres_J_mol = R*T*(-T*a_T + Z - 1)`.
- `Sres_J_mol_K = R*(-T*a_T - a)`, with the ideal gas at the same T and density as reference.
- `Sres_TP_J_mol_K = Sres_J_mol_K + R*log(Z)`, with the ideal gas at the same T and P as reference.
- `Gres_TP_J_mol = R*T*(a + Z - 1 - log(Z))`.

The default entropy convention matches the supplied public reference values. The additional fixed-pressure entropy implements Appendix A.48. For example, PUB-04's default entropy is approximately -2.7223 J/(mol K); its fixed-pressure entropy includes the additional `R*log(0.8376)` term.

`lnphi` contains natural logarithms of fugacity coefficients. Component chemical potentials use unconstrained mole-fraction derivatives before applying the normalization correction in Appendix A.33. Differentiating the complete Helmholtz expression includes the explicit `-(m_k-1)*log(g_kk)` chain derivative omitted from the printed A.35 expression.

## Numerical methods and scope

Hard-chain and dispersion Helmholtz energies implement Appendix A.4–A.19 and Table 1. Lorentz–Berthelot combining rules use `sigma_ij=(sigma_i+sigma_j)/2` and `epsilon_ij/k=sqrt(epsilon_i/k * epsilon_j/k)*(1-kij)`.

Temperature and composition derivatives use an internal first-order forward differentiation scalar. Analytic pressure follows Appendix A.25–A.31; density derivatives of pressure use the same differentiation machinery. Factored density moments avoid singular divisions at zero density.

Density searches bracket pressure extrema using a combined logarithmic and linear packing-fraction grid, then solve on increasing pressure branches with safeguarded Newton iterations. Packing fractions are bounded by `pi/(3*sqrt(2))`. The pressure residual tolerance includes a small absolute floor proportional to the isotherm pressure scale to accommodate cancellation in dense phases.

`"vapor"` selects the lowest mechanically stable density root; `"liquid"` selects the highest. If only one root exists, both select it. `"stable"` selects the root with minimum homogeneous Gibbs energy at the supplied composition. This does not perform a global mixture flash or a tangent-plane stability analysis.

The binary bubble solver solves both component fugacity equalities in log pressure and vapor-composition log odds. It uses parameter-derived initial guesses and pure saturation calculations when available, safeguards Newton steps with a line search, and rejects homogeneous or reversed-density solutions. Exact composition endpoints use pure saturation. Near critical points, exceptionally narrow density branches, or difficult parameter sets may fail to converge; failure is reported explicitly. Grid-based root enumeration cannot guarantee detection of arbitrarily narrow branches.

Association, explicit polar contributions, solid phases, ideal-gas heat capacities, and multiphase flashes are outside scope. Fixed-density pressure evaluation may return negative pressure in a model's metastable region; its convergence flag means the EOS was evaluated successfully, not that the state is thermodynamically stable.

## Self-tests and frozen submission note

Run the supplied tests from the project root with:

    using Pkg
    Pkg.test()

Tests cover all 20 supplied public states, Helmholtz density and temperature derivative identities, fugacity/Gibbs consistency, entropy conventions, zero density, density branch selection, identical-component and genuine binary bubble calculations, composition endpoints, and invalid inputs. Reference rows are used only by tests.

The manifest is `submission.toml`; the entry file is `src/PCSAFT.jl`, module `PCSAFT`. A reasoning-based review checked equations, unit conversions, entropy references, composition derivatives, root selection, bubble residuals, and Julia source structure. No compiler or tests were executed in this tool-free attempt; execution and numerical validation remain for the runner.
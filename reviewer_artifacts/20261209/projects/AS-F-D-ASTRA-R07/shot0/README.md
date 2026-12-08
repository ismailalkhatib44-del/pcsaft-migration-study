# PCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one- and two-component systems, based on Gross and Sadowski (2001), Table 1 and Appendix A. Association and explicit polar contributions are outside scope. Calculation code accepts component parameters directly and contains no compound database, reference-state lookup, or external dependency.

Requires Julia 1.9 or later.

## Loading and manifest

From the project directory:

    julia --project=.

Then:

    using PCSAFT

The evaluator manifest is `submission.toml`. It names `src/PCSAFT.jl`, module `PCSAFT`, and the three exported functions below. The source can also be loaded directly with `include("src/PCSAFT.jl")`.

## Inputs and units

Use consistent component order in all arrays.

- Temperature: K.
- Pressure: Pa.
- Molar density: mol/m3.
- `x`: nonnegative mole fractions summing to one. Roundoff within 1e-8 is normalized.
- `m`: positive segment numbers; values below one are permitted.
- `sigma_A`: positive segment diameters in angstrom.
- `epsilon_K`: positive epsilon/k values in K.
- `molar_mass_g_mol`: positive molar masses in g/mol, as explicitly named by the required interface.
- `kij`: finite symmetric matrix with zero diagonal. Values within 1e-12 of the symmetry/diagonal requirements are reconciled.

Outputs use Pa, mol/m3, kg/m3, J/mol, and J/(mol K), as applicable. Fugacity coefficients are returned as dimensionless natural logarithms, `lnphi`.

Constants are R = 8.31446261815324 J/(mol K) and N_A = 6.02214076e23 mol^-1. Internally, molecular number density in angstrom^-3 equals molar density times N_A times 1e-30. The corresponding Boltzmann constant is R/N_A.

## Homogeneous state

    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Example using the supplied nitrogen/methane fixture:

    T = 298.15
    P = 8.0e6
    x = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    masses = [28.0134, 16.0425]
    kij = [0.0 0.030; 0.030 0.0]
    result = evaluate_state(T, P, x, m, sigma, epsilon, masses, kij, "stable")

Required outputs are `rho_mol_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`, `lnphi`, and `converged`. Additional outputs include mass density, pressure-referenced residual entropy, residual Gibbs energy, packing fraction, root count, pressure closure error, and a message.

The phase argument is:

- `"vapor"`: smallest mechanically stable density root.
- `"liquid"`: largest mechanically stable density root.
- `"stable"`: root with minimum molar Gibbs energy among the mechanically stable homogeneous roots.

If only one root is available, vapor and liquid requests return that same homogeneous root. `"stable"` does not perform a global mixture flash or tangent-plane stability analysis. At pure saturation, equal-Gibbs roots can be selected within numerical precision.

Density roots are restricted to packing fractions below pi/(3 sqrt(2)). Pressure branches are found using a combined dilute/dense grid, derivative sign changes, and refinement of derivative minima. Bracketed Newton iteration solves each admissible monotone branch.

## Residual-property conventions

Let a = Ares/(nRT), with a_T evaluated at fixed molar density and composition. The implementation uses:

    Z = 1 + rho * a_rho
    Ares = R*T*a
    Hres = R*T*(Z - 1 - T*a_T)
    Sres_J_mol_K = -R*(a + T*a_T)
    Sres_PT_J_mol_K = Sres_J_mol_K + R*log(Z)
    Gres_J_mol = R*T*(a + Z - 1 - log(Z))

The supplied public entropy values correspond to the fixed-density ideal-gas reference, so that convention is used for the required `Sres_J_mol_K` field. Appendix A.48 uses the pressure reference; it is available as `Sres_PT_J_mol_K`.

Returned `Z` is the full compressibility factor. The public website's displayed field was Z-1.

Fugacity coefficients use Appendix A.32-A.33. For a binary system, differentiating along x=(y,1-y) gives:

    lnphi[1] = a + Z - 1 - log(Z) + x[2]*a_y
    lnphi[2] = a + Z - 1 - log(Z) - x[1]*a_y

Thus sum(x .* lnphi) equals Gres/(RT), including at pure-composition endpoints.

The hard-chain and dispersion Helmholtz expressions are differentiated directly with a small internal second-order differentiation type. This includes the explicit chain-weight derivative missing from printed equation A.35 and avoids copying derivative-label or derivative-factor errors from the paper.

## Fixed-density pressure

    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

For example:

    fixed = evaluate_pressure(T, 3500.0, x, m, sigma, epsilon, kij)

Returns `P_Pa`, `Z`, `Ares_J_mol`, and `converged`, with additional packing-fraction and mechanical-stability information.

Zero density returns P=0, Z=1, and Ares=0. Negative density or a packing fraction at or above the supported physical bound raises an error. A finite fixed-density evaluation can have negative pressure or mechanical instability; these properties do not by themselves mean the algebraic EOS evaluation failed.

## Binary bubble point

    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Example:

    bubble = bubble_point(
        300.0, [0.5, 0.5],
        [2.0020, 3.0576], [3.6184, 3.7983], [208.110, 236.770],
        [44.0956, 86.1754], zeros(2, 2))

Returns `P_Pa`, normalized `y_vapor`, `rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`. Diagnostics include the largest logarithmic fugacity residual and the refinement iteration count.

The solver uses multiple initial estimates followed by damped Newton iteration in log pressure and vapor-composition logit. Its Jacobian follows from Helmholtz derivatives. Fugacity equality is checked for both components:

    log(x_liquid[i]) + lnphi_liquid[i]
        = log(y_vapor[i]) + lnphi_vapor[i]

Endpoint compositions [1,0] and [0,1] use active-component saturation fugacity equality. Two-component parameter arrays are still required. Distinct phases are checked using packing fraction rather than imposing molar-density ordering on asymmetric mixtures.

No vapor-pressure correlations, critical-property database, fitted public-case rules, or external thermodynamic calls are used. A missing or numerically unresolved bubble point returns `converged=false`; convergence near the critical limit is not guaranteed. Solutions with packing-fraction separation of 1e-6 or less are not reported as resolved two-phase states.

## Failure behavior

Invalid dimensions, nonfinite inputs, nonpositive temperature or specified pressure, invalid compositions, and invalid parameter matrices raise clear argument/domain errors.

Unsuccessful density and bubble solves return `converged=false`, a message, and NaN result fields. Always inspect `converged` before using numerical results. Finite-precision calculations can also fail for extreme parameter or state magnitudes.

## Self-checks and finalization status

Run:

    julia --project=. test/runtests.jl

The tests contain all 20 supplied public states, with their fixture parameters, plus zero-density limits, pressure closure, derivative identities, Gibbs/fugacity consistency, component permutation, pure-component limits, subcritical branch selection, bubble fugacity equality, and input validation. Public reference rows appear only under `test/`.

The project was reviewed against the supplied equations and submission contract using reasoning only. No compilation, numerical tests, or evaluator checks were executed during preparation.

Finalization files: `submission.toml` is the manifest and `src/PCSAFT.jl` is the entry file. The executable self-checks are included but remain unrun.
# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT model for one or two components. Runtime calculations use only Julia Base and explicit component parameters. Tests use the standard-library Test module. Julia 1.9 or later is supported.

The evaluator entry points are declared in `submission.toml`; the entry file is `src/PCSAFT.jl`, module `PCSAFT`.

## Loading and usage

From the project root:

    include("src/PCSAFT.jl")
    using .PCSAFT
    x = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    masses = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    s = evaluate_state(298.15, 8.0e6, x, m, sigma, epsilon, masses, kij, "stable")
    p = evaluate_pressure(298.15, s.rho_mol_m3, x, m, sigma, epsilon, kij)

A binary bubble example:

    b = bubble_point(300.0, [0.5, 0.5], [2.0020, 3.0576], [3.6184, 3.7983], [208.11, 236.77], [44.0956, 86.1754], zeros(2, 2))

Check `converged` before using numerical results.

## Interfaces and units

`evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)` returns a NamedTuple containing `rho_mol_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`, `lnphi`, and `converged`. Additional fields include mass density, both entropy conventions, residual Gibbs energy, packing fraction, pressure closure, and density-root count.

`evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)` returns `P_Pa`, `Z`, `Ares_J_mol`, `converged`, and packing fraction. Zero density is supported. A finite direct EOS evaluation can produce negative pressure in an unstable region.

`bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)` returns `P_Pa`, normalized `y_vapor`, `rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`. It also supports a pure fluid or an exactly pure binary endpoint.

Temperature is K, pressure Pa, molar density mol/m³, energy J/mol, and entropy J/(mol K). Optional mass density is kg/m³. Input segment diameter `sigma_A` is angstrom; segment energy `epsilon_K` is epsilon/k in K; input molar mass is g/mol. Segment number m is dimensionless and may be below one.

Vectors must share component order. Mole fractions must be nonnegative and sum to one within numerical input tolerance. Parameters and molar masses must be finite and positive. `kij` must be finite, symmetric, and have zero diagonal. Invalid input raises a clear ArgumentError or DomainError. Unsuccessful solves return `converged=false` with NaN result fields.

## Thermodynamic conventions

Ares is the residual molar Helmholtz energy at equal temperature and density. Hres uses the usual equal-temperature ideal enthalpy reference. Fugacity coefficients and Gres use the ideal reference at equal temperature and pressure.

The supplied public entropy values correspond, to their displayed precision, to the equal-temperature/equal-density reference:

    Sres_TV = (Hres - Ares)/T - R*(Z - 1)

Therefore `Sres_J_mol_K` and `Sres_TV_J_mol_K` return this convention. Appendix A.48 and the supplied Fortran caloric routine use the pressure reference, exposed separately as:

    Sres_TP_J_mol_K = Sres_TV_J_mol_K + R*log(Z)

The identities `Gres = Hres - T*Sres_TP` and `Gres/(R*T) = sum(x .* lnphi)` apply. The public field displayed as compressibility is Z−1; this package returns actual Z.

Constants are R = 8.31446261815324 J/(mol K), N_A = 6.02214076e23 mol⁻¹, and k_B = R/N_A. Number density in angstrom⁻³ is molar density multiplied by N_A*1e-30. Molar masses affect only optional mass density.

## Equations and numerical behavior

The implementation follows Gross and Sadowski, “Perturbed-Chain SAFT: An Equation of State Based on a Perturbation Theory for Chain Molecules,” Ind. Eng. Chem. Res. 2001, 40, 1244–1260, DOI 10.1021/ie0003887, and the supplied Fortran parameter constants.

The entire A.11 denominator is inverted, correcting the documented misprint. Differentiating the complete chain energy also includes the explicit component chain term absent from printed A.35. The Fortran b-coefficient row multipliers are applied exactly once.

One Helmholtz kernel supplies energy and its temperature/composition derivatives. Analytic compressibility equations supply pressure; internal forward differentiation supplies pressure slopes. Composition derivatives hold molecular density fixed and treat mole fractions as independent coordinates. Temperature derivatives include the effective-diameter dependence and both dispersion energy factors.

Density iteration partitions the physical packing domain at stationary pressure points, then refines bracketed roots with safeguarded Newton steps. Pressure closure includes a relative tolerance and a floating-point resolution allowance for dense-liquid cancellation. Final properties use the refined density. The state's Z is P/(rho*R*T), with calculated EOS pressure returned separately.

`"vapor"` selects the lowest-density mechanically stable root; `"liquid"` selects the highest. `"stable"` selects the homogeneous root with minimum molar residual Gibbs energy at the supplied composition. If there is only one admissible root, all selectors return it. This selection does not perform a global composition stability or flash calculation.

Bubble calculations use log pressure, a vapor-composition logit, fugacity equality, multiple EOS-derived seeds, and damped iteration. Pure saturation follows equality of vapor/liquid Gibbs energies. Collapsed identical phases are rejected. Bubble solutions are coexisting selected branches; a global mixture stability search is not included. Critical coalescence, unrepresentable parameter magnitudes, or unresolved roots can return failure. Association, explicit polar terms, heat capacities, and general multicomponent flash calculations are outside this project.

## Self-checks and finalization

Run `julia --project=. test/runtests.jl` or `julia --project=. -e 'using Pkg; Pkg.test()'`.

Tests cover all 20 supplied public reference states, input validation, the zero-density limit, positive m below one, component permutation, pure composition endpoints, pressure round trips, Helmholtz density derivatives, temperature derivatives, Gibbs/fugacity identities, pure saturation, and binary bubble closure. Reference data and compound labels occur only in test files. Tolerances account for displayed rounding and historical constant differences.

The source's fixed-number-density illustration is recreated with explicit frozen N2/CH4 parameters because its original parame.inp was not supplied.

Finalization record: manifest `submission.toml`; entry `src/PCSAFT.jl`; module `PCSAFT`. The equations, interfaces, units, derivative constraints, coefficient multipliers, entropy references, and convergence conditions received a reasoning-based consistency review. No compilation or tests were executed in the frozen tool-free session; the included tests remain unexecuted.
# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation of state for one or two components. Inputs are explicit component parameters. The calculation code has no component database, public-case identifiers, external dependencies, or thermodynamic lookup tables.

Julia 1.9 or later is required. From the project directory, load with `using PCSAFT` under `julia --project=.`. Alternatively:

    include("src/PCSAFT.jl")
    using .PCSAFT

The discovery manifest is `submission.toml`. Its entry file is `src/PCSAFT.jl`, its module is `PCSAFT`, and its entry functions are `evaluate_state`, `evaluate_pressure`, and `bubble_point`.

## Inputs and units

All component vectors use the same order. `m` is dimensionless, `sigma_A` is in angstrom, `epsilon_K` means epsilon/k_B in kelvin, and `molar_mass_g_mol` is in g/mol. Temperature is K, pressure is Pa, and molar density is mol/m^3. The dimensionless interaction matrix must be symmetric with zero diagonal.

Finite nonnegative compositions with positive sum are normalized once at the public boundary. Independent internal composition derivatives are not normalized. Positive segment numbers below one are allowed, as in the supplied argon parameterization. Parameters, temperature, and molar masses must be positive. State pressure must be positive. Fixed-density pressure permits zero density.

The constants are R = 8.31446261815324 J/(mol K), N_A = 6.02214076e23 mol^-1, and k_B = R/N_A. Internally, molecular number density is molar density times N_A times 1e-30, in molecules/angstrom^3. Packing fraction is pi/6 times number density times sum(x_i m_i d_i^3). Calculations are restricted to packing fractions below pi/(3 sqrt(2)).

## Homogeneous states

    m = [1.0000, 2.0020]
    sigma = [3.7039, 3.6184]
    epsilon = [150.030, 208.110]
    mass = [16.0425, 44.0956]
    kij = zeros(2, 2)
    x = [0.5, 0.5]

    s = evaluate_state(423.15, 2e6, x, m, sigma, epsilon, mass, kij, "stable")

The required positional signature is:

    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

`"vapor"` selects the lowest mechanically stable density root, `"liquid"` selects the highest, and `"stable"` selects minimum Gibbs energy among mechanically stable homogeneous roots at the supplied composition. A sole root is returned for either explicit phase label. This selection does not perform a mixture flash or a global composition-stability analysis.

Results include `rho_mol_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`, `lnphi`, and `converged`. Additional outputs are `P_Pa`, `mass_density_kg_m3`, `packing_fraction`, `Gres_J_mol`, both explicitly named entropy conventions, and `message`. Fugacity coefficients can be obtained with `exp.(s.lnphi)` when their magnitude is representable.

## Residual conventions

Let a = Ares/(RT), with a_T evaluated at fixed molar density and composition.

- Ares = RT a is relative to the ideal gas at the same temperature and density.
- Hres = RT[-T a_T + Z - 1].
- `Sres_J_mol_K` and `Sres_Trho_J_mol_K` equal R[-T a_T - a], matching the supplied public reference table.
- `Sres_TP_J_mol_K` adds R log(Z), giving the pressure-reference residual entropy in paper equation A.48 and the Fortran H_EOS routine.
- Gres = RT[a + Z - 1 - log(Z)] = Hres - T Sres_TP.
- log(phi_i) = a + Z - 1 - log(Z) + a_xi - sum(x_j a_xj).

The public reference table displays Z-1 under its compressibility label. This package returns the full Z. The entropy convention difference between the public table and the paper is deliberately exposed through separate fields.

## Fixed-density pressure

    q = evaluate_pressure(423.15, s.rho_mol_m3, x, m, sigma, epsilon, kij)

The signature is:

    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Outputs are `P_Pa`, `Z`, `Ares_J_mol`, `converged`, `packing_fraction`, and `message`. At zero density the result is P = 0, Z = 1, Ares = 0. A negative pressure on a homogeneous EOS isotherm can be returned successfully; this interface does not take a logarithm of Z or imply that the point is an equilibrium state.

## Bubble points

For a propane/hexane example:

    b = bubble_point(
        300.0, [0.4, 0.6],
        [2.0020, 3.0576],
        [3.6184, 3.7983],
        [208.110, 236.770],
        [44.0956, 86.1754],
        zeros(2, 2))

The signature is:

    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Outputs include `P_Pa`, normalized `y_vapor`, `rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`. `fugacity_residual` measures the maximum absolute component log-fugacity mismatch; for pure endpoints it is the corresponding pure-fluid mismatch. Pure endpoints and one-component inputs use a saturation calculation.

The solver uses EOS-derived pure saturation estimates when available, multiple Newton starts, normalized vapor-composition iteration, and pressure bracketing. Accepted binary solutions have a maximum log-fugacity residual no larger than 1e-8 and pressure closure in both phases. Distinct packing fractions exclude coincident-phase solutions. Cross-composition molar-density ordering is not imposed, because molecular sizes can differ.

## Numerical implementation and failures

The Helmholtz kernel uses the full-precision dispersion coefficients in the supplied Fortran. Analytical pressure follows Appendix A. A small forward differentiation implementation supplies temperature and unconstrained composition derivatives, including the direct chain-composition term omitted from printed equation A.35. C1 includes the reciprocal missing from the printed right-hand side of A.11.

Density-independent moment ratios and `log1p` avoid zero-density singularities. Pressure extrema divide an isotherm into monotonic intervals. A combined logarithmic/linear scan and local extremum searches locate spinodals; bracketed Newton iterations then refine mechanically stable roots. Evaluated properties are recomputed at the returned root.

Invalid inputs raise `ArgumentError`. Unsuccessful state or equilibrium searches return `converged=false`, NaN result fields, and a message. Always inspect convergence before using results. A failed bubble search is not proof that no equilibrium exists. Near-critical coalescence, extreme parameters, very low saturation pressures, and complicated phase behavior can exceed the finite-resolution or floating-point capabilities of the solver. Global mixture stability, association, polar contributions, solid phases, and caloric ideal-gas contributions are outside scope.

## Checks and provenance

Run the included checks from the project directory:

    julia --project=. test/runtests.jl

Or use Julia's package test command:

    julia --project=. -e 'using Pkg; Pkg.test()'

Tests cover all 20 supplied public reference rows with allowances for displayed rounding and numerical constants. They also check pressure round trips, Helmholtz derivatives, entropy-reference conversion, Gibbs/fugacity identities, component permutation, dilute limits, composition endpoints, pure saturation, binary bubble closure, identical-component coexistence, and input validation. Public reference data are confined to the test directory.

Scientific provenance: the supplied `PC_SAFT_PROP.f`, especially PERTPAR, F_EOS, P_EOS, PHIEOS, and H_EOS; and Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887, especially Table 1 and Appendix A.

Finalization note: `submission.toml` identifies `src/PCSAFT.jl` and all required interfaces. The final review checked equations, dimensions, derivative constraints, units, and interface consistency by reasoning from the supplied packet. No tools, compilation, or numerical tests were executed during this frozen tool-free attempt. The included tests are runnable checks, not claimed passing results.
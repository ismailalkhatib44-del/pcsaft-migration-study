# PCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one or two components, based on the supplied Gross Fortran and Gross–Sadowski 2001 equations. Only Julia standard libraries are used. The implementation accepts explicit parameters and contains no compound database or reference-case recognition.

## Loading and interfaces

From the project directory:

    julia --project=. -e 'using PCSAFT'

Alternatively, include `src/PCSAFT.jl` and use `.PCSAFT`. The manifest is `submission.toml`.

    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Example:

    using PCSAFT
    s = evaluate_state(
        298.15, 1.0e6, [1.0],
        [1.0], [3.7039], [150.03], [16.0425],
        zeros(1, 1), "stable",
    )
    println(s)

All component vectors use the same order. Temperature is K, pressure Pa, molar density mol/m³, molar mass g/mol, energy J/mol, and entropy J/(mol K). `sigma_A` is in angstrom; `epsilon_K` is epsilon/k in K. Segment numbers and diameters must be positive; energy parameters may be zero. Composition must be finite, nonnegative, and sum to one within 1e-10. `kij` must be finite, symmetric, and have a zero diagonal. Small normalization and symmetry roundoff is removed after validation.

Constants are R = 8.31446261815324 J/(mol K), NA = 6.02214076e23 mol⁻¹, kB = R/NA, and Julia's Float64 value of pi. Internal molecular number density is angstrom⁻³; one angstrom³ is 1e-30 m³. Molar masses affect only mass-density conversion.

## State selection and outputs

State outputs include `rho_mol_m3`, `rho_mass_kg_m3`, `P_Pa`, total `Z`, `Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`, `Sres_TP_J_mol_K`, `Gres_J_mol`, `lnphi`, and `converged`. Fugacity coefficients are natural logarithms; use `exp.(s.lnphi)` if needed.

`"vapor"` selects the lowest-density mechanically stable pressure root, and `"liquid"` the highest-density root. Both return the same root when only one admissible root exists. `"stable"` minimizes residual molar Gibbs energy among homogeneous roots at the requested composition. It does not perform a mixture flash or certify global stability against composition changes.

Fixed-density pressure returns `P_Pa`, `Z`, `Ares_J_mol`, and `converged`. Zero density gives the ideal-gas limit. Densities at or above the segment close-packing limit pi/(3 sqrt(2)) are rejected. A negative pressure or mechanically unstable result at prescribed density is a mathematical EOS evaluation.

The bubble solver returns `P_Pa`, normalized `y_vapor`, both phase molar densities, and `converged`. It solves pressure equality and both component fugacity equalities using multistart damped Newton iteration with analytic Jacobians. Accepted results require distinct phases, positive mechanical stability, and agreement with the selected density branches. Pure endpoints and one-component inputs use pure saturation.

## Entropy convention and repair

The disclosed failures identify a reference-state mismatch in entropy. The earlier `Sres_J_mol_K` used the ideal-gas reference at the same temperature and pressure. The supplied public entropy values instead use the ideal-gas reference at the same temperature and molar density. Their difference is R log(Z), as given by paper equation A.47.

The repaired `Sres_J_mol_K` therefore returns Sres(T,v). The additional `Sres_TP_J_mol_K` explicitly retains Sres(T,P). This correction applies to arbitrary valid parameters. It introduces no fitted correction or case-specific values. The Helmholtz expression, derivatives, pressure roots, enthalpy, fugacity, Gibbs energy, and coexistence algorithms are retained.

For a = Ares/(RT), with temperature derivatives at fixed molecular density and composition:

    Z = 1 + rho * da/drho
    Ares = RT * a
    Hres = RT * (-T * da/dT + Z - 1)
    Sres_J_mol_K = R * (-T * da/dT - a)
    Sres_TP_J_mol_K = Sres_J_mol_K + R * log(Z)
    Gres = RT * (a + Z - 1 - log(Z))
    Gres = Hres - T * Sres_TP_J_mol_K
    Hres - T * Sres_J_mol_K = Ares + RT * (Z - 1)

Composition derivatives treat mole fractions independently before forming:

    lnphi[k] = a + Z - 1 + da/dx[k] - sum(x .* da/dx) - log(Z)

The hard-chain and both dispersion contributions are included. The full expression in A.11 is inverted, following the correction in the supplied Fortran comments.

## Failure behavior and limits

Invalid inputs throw `ArgumentError`, `DimensionMismatch`, or `DomainError`. Unsuccessful state and bubble calculations return `converged=false`, a message, and NaN result fields. Always inspect the convergence flag.

Pressure roots use a grid, pressure extrema, refinement near shallow derivative minima, and safeguarded Newton steps. Float64 precision and finite search resolution limit extremely dilute condensed states and solutions arbitrarily close to criticality. The bubble calculation does not guarantee discovery of every coexistence solution. Association, polar terms, temperature-dependent interaction parameters, and more than two components are outside scope.

## Validation and finalization

    julia --project=. -e 'using Pkg; Pkg.test()'
    julia --project=. examples/validate_public.jl

Included tests compare all twenty public states, including repaired entropy, and check pressure round trips, limits, permutation, absent components, thermodynamic derivatives, both entropy conventions, fugacity identities, validation, and coexistence.

Manifest: `submission.toml`. Entry file: `src/PCSAFT.jl`. The repair was checked by reasoning against the disclosed entropy differences and equations A.47–A.50. No tools, compilation, or tests were run during this frozen repair attempt.
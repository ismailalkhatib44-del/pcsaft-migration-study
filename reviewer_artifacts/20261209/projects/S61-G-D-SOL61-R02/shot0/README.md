# PCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one or two components, using the supplied Gross Fortran and Gross–Sadowski 2001 equations. Only Julia standard libraries are used. Component parameters are explicit; the scientific implementation contains no compound database or reference-case recognition.

## Loading

From the project directory:

    julia --project=. -e 'using PCSAFT'

Alternatively, include `src/PCSAFT.jl` and use `.PCSAFT`.

`submission.toml` registers `src/PCSAFT.jl`, module `PCSAFT`, and the three public functions.

## Inputs and units

All component vectors have the same order. Inputs are:

- Temperature: K.
- Pressure: Pa.
- Molar density: mol/m³.
- `m`: positive segment numbers; values below one are supported.
- `sigma_A`: positive segment diameters in angstrom.
- `epsilon_K`: nonnegative epsilon/k values in K.
- Molar masses: positive g/mol.
- Composition: finite nonnegative mole fractions summing to one within 1e-10.
- `kij`: finite symmetric matrix with zero diagonal.

Small normalization and symmetry roundoff is removed after validation. Association, polar contributions, temperature-dependent interaction parameters, and more than two components are outside scope.

Constants are R = 8.31446261815324 J/(mol K), Avogadro's constant = 6.02214076e23 mol⁻¹, kB = R/NA, and Julia's Float64 value of pi. Internally, number density is expressed in angstrom⁻³; 1 angstrom³ = 1e-30 m³.

## Homogeneous state

Example for methane:

    using PCSAFT
    s = evaluate_state(
        298.15, 1.0e6, [1.0],
        [1.0], [3.7039], [150.03], [16.0425],
        zeros(1, 1), "stable",
    )
    println(s)

The signature is:

    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Required outputs are `rho_mol_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`, `lnphi`, and `converged`. Additional outputs include mass density, residual Gibbs energy, calculated pressure, and packing fraction.

`Z` is the total compressibility factor. Fugacity coefficients are supplied as natural logarithms; use `exp.(s.lnphi)` when desired.

`"vapor"` selects the lowest-density mechanically stable pressure root, and `"liquid"` the highest-density root. If only one admissible root exists, both selectors return it. `"stable"` minimizes residual molar Gibbs energy among admissible homogeneous roots at the requested composition. It does not perform a mixture flash or certify global stability against composition changes.

## Fixed-density pressure

    p = evaluate_pressure(
        298.15, 411.07, [1.0],
        [1.0], [3.7039], [150.03], zeros(1, 1),
    )

The signature is:

    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Outputs include `P_Pa`, total `Z`, `Ares_J_mol`, and `converged`.

Zero density returns the ideal-gas limit. Densities at or above the segment close-packing limit pi/(3 sqrt(2)) are rejected. At a prescribed density, a negative EOS pressure or a mechanically unstable state is a mathematical evaluation, not a phase-equilibrium result.

## Binary bubble point

Example for propane and n-hexane with zero interaction parameter:

    b = bubble_point(
        300.0, [0.5, 0.5],
        [2.0020, 3.0576], [3.6184, 3.7983],
        [208.11, 236.77], [44.0956, 86.1754],
        zeros(2, 2),
    )
    println(b)

The signature is:

    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Outputs include `P_Pa`, normalized `y_vapor`, `rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`. Pure-composition endpoints and one-component input use pure-fluid saturation.

The binary solver solves pressure equality and equality of both component fugacities. It uses multiple starting pressures and compositions, analytic Jacobians from Helmholtz derivatives, and damped steps. Accepted solutions must retain distinct liquid and vapor phases, positive mechanical stability, and agreement with the selected density branches. No solution, including a supercritical pure endpoint, returns `converged=false`.

## Thermodynamic conventions

The core computes a = Ares/(RT). It includes the hard-chain reference and both dispersion contributions. The full expression in equation A.11 is inverted, as corrected in the supplied Fortran comments.

All temperature derivatives hold molecular density and composition fixed. Composition derivatives treat mole fractions independently before forming the residual chemical potentials.

The returned properties obey:

    Z = 1 + rho * da/drho
    Hres = RT * (-T * da/dT + Z - 1)
    Sres = R * (-T * da/dT - a + log(Z))
    Gres = RT * (a + Z - 1 - log(Z))
    lnphi[k] = a + Z - 1 + da/dx[k] - sum(x .* da/dx) - log(Z)

Entropy is residual entropy at the same temperature and pressure as the ideal-gas reference. Helmholtz energy is the residual Helmholtz energy at the same temperature and density. Molar masses only affect mass-density conversion.

## Failure behavior and numerical limits

Invalid inputs throw `ArgumentError`, `DimensionMismatch`, or `DomainError`. Unsuccessful state and bubble calculations return `converged=false`, a message, and NaN-valued result fields. Always inspect the convergence flag.

Pressure roots are bracketed using a grid, pressure extrema, and additional refinement near shallow derivative minima. Refinement uses safeguarded Newton steps. Float64 precision and finite search resolution limit extremely dilute condensed states and solutions arbitrarily close to criticality. The bubble solver is a safeguarded multistart calculation, not a guarantee of finding every coexistence solution.

The legacy interactive driver, COMMON blocks, overwritten test conditions, inconsistent parameter-array layouts, and uninitialized wrapper caloric outputs are not retained.

## Validation

Run standard-library tests:

    julia --project=. -e 'using Pkg; Pkg.test()'

Run the comparison with all twenty supplied public rows:

    julia --project=. examples/validate_public.jl

Tests cover public density/energy comparisons, pressure/state round trips, dilute and zero-density limits, component permutation, an absent component, numerical thermodynamic derivative checks, residual Gibbs/fugacity identities, invalid inputs, pure saturation, and binary fugacity equality.

The public entropy column is inconsistent with the paper's thermodynamic identities. For example, PUB-03's listed Ares, Hres, and Z imply Sres approximately -0.3934 J/(mol K), whereas its listed entropy is -0.2367. The comparison script reports both the implementation's entropy difference and this reference inconsistency. The source follows the paper's definitions rather than adjusting equations to those rows.

Finalization note: the manifest is `submission.toml`; the entry file is `src/PCSAFT.jl`. Equation, derivative, interface, and unit consistency were reviewed by reasoning. The tests and comparison script are included but were not executed in the frozen tool-free environment.
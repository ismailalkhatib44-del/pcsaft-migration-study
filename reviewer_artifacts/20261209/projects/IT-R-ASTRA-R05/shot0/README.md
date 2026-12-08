# TitanPCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one or two components. It implements the supplied Gross–Sadowski hard-chain and dispersion equations using explicit parameters. Association and polar contributions are outside scope.

Julia 1.9 or later is required. The implementation uses Base only; the optional tests use the standard-library Test module. No database, network access, external executable, or package installation is required.

## Loading and examples

From the project directory:

    julia --project=. examples/demo.jl

In Julia:

    using TitanPCSAFT
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.2, 0.8]
    s = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, mass, kij, "liquid")
    p = evaluate_pressure(90.0, s.rho_mol_m3, x, m, sigma, epsilon, kij)
    b = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

The evaluator can instead include `src/TitanPCSAFT.jl` directly and access `TitanPCSAFT.evaluate_state`, `TitanPCSAFT.evaluate_pressure`, and `TitanPCSAFT.bubble_point`. Their names are declared in `submission.toml`.

## Inputs and outputs

Temperature is K, pressure Pa, and density mol/m3. Segment diameter `sigma_A` is angstrom, segment energy `epsilon_K` is epsilon/kB in K, and segment count `m` is dimensionless. The contract's molar-mass argument is g/mol; the additional mass-density output is kg/m3.

Supply all vectors in the same component order. Fractions must be finite, nonnegative, and sum to one within 1e-8; only this rounding discrepancy is normalized. Parameters and molar masses must be finite and positive. `kij` must be finite, symmetric, and have zero diagonal. Inputs are copied and never mutated.

The unlike-segment combining rules are:

    sigma_ij = (sigma_i + sigma_j)/2
    epsilon_ij = sqrt(epsilon_i * epsilon_j) * (1 - kij_ij)

Each call treats the supplied `kij` as temperature independent. A temperature-dependent interaction model would require its derivatives for caloric properties and is not implied by this interface.

`evaluate_state` returns all contract fields, natural logarithms of fugacity coefficients in `lnphi`, mass density, residual chemical potentials divided by RT, computed pressure, and a pressure residual. `"vapor"` chooses the lowest mechanically stable density root; `"liquid"` chooses the highest. With one root these choices coincide. `"stable"` chooses the minimum homogeneous Gibbs energy among the mechanically stable roots at the specified composition. This selection is not a mixture flash or a global test against composition-changing phase separation.

`evaluate_pressure` evaluates a specified density directly, including negative-pressure or mechanically unstable portions of an isotherm. Zero density returns P=0, Z=1 and Ares=0. Densities with packing fraction at least one are rejected.

`bubble_point` accepts two components and solves equality of both component fugacities with a common pressure. Exact zero/one composition endpoints use pure-fluid saturation. Check `converged` before using its physical outputs. Failed bubble searches return false, NaN outputs, and a diagnostic message. Invalid inputs raise `ArgumentError`; unsuccessful homogeneous calculations raise `CalculationError`.

## Thermodynamic conventions

The gas constant is exactly the contract value:

    R = 8.31446261815324 J/(mol K)

Avogadro's constant is 6.02214076e23 mol^-1 and one angstrom is 1e-10 m. Their implied Boltzmann constant is R/NA, approximately 1.380649e-23 J/K. Internal molecular density is expressed in molecules/angstrom^3.

Let `a = Ares/(R*T)` and let rho denote molar density. The implementation uses:

    Z = 1 + rho * (da/drho)_T,x
    Ares = R*T*a
    Hres = R*T*(Z - 1 - T*(da/dT)_rho,x)
    Sres = -R*(a + T*(da/dT)_rho,x)
    mu_res_i/(R*T) = a + Z - 1 + da/dx_i - sum_j(x_j*da/dx_j)
    ln(phi_i) = mu_res_i/(R*T) - ln(Z)

Composition derivatives hold total molar density fixed and perturb an individual fraction without renormalization; the weighted subtraction imposes the physical composition constraint.

The required `Sres_J_mol_K` is the entropy departure from ideal gas at the same temperature and density. This convention matches the supplied public reference values and satisfies:

    Hres = Ares + T*Sres + R*T*(Z - 1)

The entropy departure at equal temperature and pressure differs by R*ln(Z); it is separately returned as `Sres_TP_J_mol_K`. Energies are J/mol and entropies J/(mol K). Z is the total compressibility factor, not the Z-1 displayed in the supplied reference screenshots.

## Numerics and limitations

One Helmholtz implementation supplies hard-chain and dispersion contributions. Pressure uses its analytic density derivative. Temperature and composition derivatives use complex-step differentiation of the same expressions. Moment ratios and `log1p` avoid density divisions and dilute-limit cancellation.

Density inversion locates spinodals, brackets mechanically stable intervals, and bisects pressure roots. Additional local searches detect narrow slope reversals near criticality. The search extends to packing fraction 1-1e-8. It checks the final pressure residual with a relative tolerance plus a floating-point cancellation allowance based on the pressure scale.

Bubble iteration uses log-pressure and vapor log-odds, damped Newton steps, fugacity substitution, and multiple parameter-derived starting points. Pure saturation initializations are computed from this EOS. No public reference row is used by the implementation.

A numerical root search cannot guarantee discovery of every branch for extreme parameters. Critical or nearly coalesced phases are deliberately not reported as bubble solutions: the required liquid/vapor molar-density ratio exceeds 1.0001. Very low-pressure liquid roots can also become limited by cancellation. Nonconvergence is reported explicitly.

## Migration and scientific provenance

The source model is Daniel Cordier's supplied Titan Fortran 2008 implementation. Its principal scientific reference is Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887. The original project's citation guidance additionally names Cordier et al. (2017), DOI 10.1038/s41550-017-0102.

This migration retains the supplied universal coefficients, segment-diameter temperature dependence, combining rules, contact function, and hard-chain and dispersion terms. It replaces global database state and process-stopping routines with explicit inputs, local calculation state, and exceptions.

The unfinished association routine, console-formatting library, solid heat-capacity tables, and empirical ideal-gas heat-capacity adjustments are not part of the non-associating contract. Residual enthalpy is obtained from the dimensionless Helmholtz derivative at fixed density, correcting the source routine's constant-pressure differentiation path. Mixture mass density uses composition-weighted molar mass.

## Verification and frozen-delivery note

Run the included checks with:

    julia --project=. test/runtests.jl

The tests cover all 20 supplied public reference states, pressure inversion, dilute and zero-density limits, independent finite-difference thermodynamic identities, component permutation, pure endpoints, invalid inputs, distinct Titan liquid/vapor roots, and binary bubble fugacity equality.

This delivery was reviewed by reasoning only under the tool-free envelope; compilation and tests were not executed. The review checked coefficient transcription, SI conversions, fixed-density derivatives, entropy conventions, phase-root selection, exclusion of homogeneous bubble solutions, input validation, and module/include structure.

Submission manifest: `submission.toml`. Entry file: `src/TitanPCSAFT.jl`. Self-check suite: `test/runtests.jl`.
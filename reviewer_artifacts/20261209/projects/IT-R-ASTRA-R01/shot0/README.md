# TitanPCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one or two components. Only Julia standard libraries are used. Julia 1.9 or later is required.

The evaluator interface is declared in `submission.toml`; its entry file is `src/TitanPCSAFT.jl`. Load with `using TitanPCSAFT` under `julia --project=.`. Alternatively, include the entry file and use `.TitanPCSAFT`.

## Example

    using TitanPCSAFT

    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    liquid = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon,
                            mass, kij, "liquid")
    pressure = evaluate_pressure(90.0, liquid.rho_mol_m3,
                                 x, m, sigma, epsilon, kij)
    bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)
    if bubble.converged
        println((bubble.P_Pa, bubble.y_vapor))
    end

All component properties are supplied explicitly; names and reference-case identifiers play no role in calculations.

## Units and conventions

Inputs are temperature in K, pressure in Pa, molar density in mol/m³, segment diameter in angstrom, segment energy divided by Boltzmann's constant in K, and molar mass in g/mol. Outputs use SI. `rho_kg_m3` converts molar mass to kg/mol.

Constants are `R = 8.31446261815324 J/(mol K)`, `NA = 6.02214076e23 mol⁻¹`, and one cubic angstrom equals `1e-30 m³`. Molecular number density is internal only. `Z` is the total compressibility factor, not the reference website's displayed `Z-1`.

Let `a = Ares/(RT)` and let `a_T` denote its derivative at fixed molar density and composition:

- `Ares = RT a`.
- `Ures = -RT² a_T`.
- `Hres = Ures + RT(Z-1)`.
- `Sres = -R(a + T a_T)`.
- `lnphi_i = mu_res_i/(RT) - log(Z)`.

The required `Sres_J_mol_K` uses the ideal gas at the same temperature and density, consistent with the supplied public values. The additional `Sres_TP_J_mol_K` uses the ideal gas at the same temperature and pressure and equals `Sres + R log(Z)`.

The binary interaction matrix is constant during temperature differentiation. Its elements are dimensionless. Mixing uses the arithmetic mean segment diameter and `sqrt(epsilon_i*epsilon_j)*(1-kij_ij)`.

## Solvers and validation

The pressure kernel implements hard-sphere, hard-chain, and dispersion contributions from the supplied Cordier implementation and its Gross–Sadowski coefficients. Temperature and composition derivatives use complex-step differentiation of the common Helmholtz kernel. Pressure uses the corresponding analytic density derivative.

Density solving brackets monotonic isotherm branches separated by numerically located spinodals. `"vapor"` chooses the lowest mechanically stable root and `"liquid"` the highest. With one root, both return that root. `"stable"` minimizes homogeneous molar Gibbs energy among those roots; it does not perform a mixture phase-stability or flash calculation.

The bubble solver imposes equal pressure and both component chemical potentials, uses bounded, damped Newton iterations from multiple parameter-derived starts, and verifies positive pressure, mechanical stability, and distinct phase densities. Pure-composition endpoints use saturation-pressure solving. No pure saturation pressure is invented for a supercritical component.

Searches use packing fractions below 0.99. Extremely narrow near-critical loops can evade the spinodal grid. Bubble solutions with relative density separation below 0.001 are rejected to avoid reporting the trivial identical-phase solution. Solver failure is explicit; a returned `converged=false` bubble result must not be used as a physical state.

Inputs are copied and validated. Mole fractions must be nonnegative and sum to one within `1e-8`; accepted rounding differences are normalized. Interaction symmetry and diagonal tolerances are `1e-12`. Zero density is supported by the pressure interface. Fixed-density states may have negative EOS pressure; this interface still returns the defined Helmholtz and pressure values.

Association, polar terms, ideal-gas heat-capacity correlations, and solid-property tables are outside this project's scope. There is no database initialization or process-global mutable thermodynamic state.

## Checks and provenance

Run the supplied checks with:

    julia --project=. test/runtests.jl

The suite covers all 20 supplied public states, pressure/state round trips, zero-density behavior, thermodynamic derivative identities, composition permutation, invalid inputs, the Titan liquid/vapor roots, and binary bubble fugacity balance.

This frozen delivery was reviewed by reasoning only; no compiler, runtime, or tests were available or executed. The review checked coefficient transcription, density conversion, fixed-density differentiation, entropy-reference conventions, chemical-potential composition derivatives, and root/fugacity residual checks.

Scientific provenance: Daniel Cordier's supplied Titan Fortran implementation (2013–2021), with the PC-SAFT equations and universal coefficients attributed therein to Gross and Sadowski, *Industrial & Engineering Chemistry Research* 40 (2001), 1244–1260, DOI `10.1021/ie0003887`. The included regression numbers are the frozen public EgiChem reference values supplied with the task. They are used only by tests.
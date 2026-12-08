# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for one or two explicitly parameterized components. It implements the hard-chain and dispersion Helmholtz contributions from Gross and Sadowski (2001), using the supplied Titan implementation as migration context. There are no runtime dependencies beyond Julia.

Load with Julia 1.8 or later:

    using TitanPCSAFT

Alternatively, include `src/TitanPCSAFT.jl` and use `.TitanPCSAFT`. The evaluator discovers the module and functions through `submission.toml`.

Example:

    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    masses = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    state = evaluate_state(110.0, 1.5e5, x, m, sigma, epsilon,
                           masses, kij, "liquid")
    pressure = evaluate_pressure(110.0, state.rho_mol_m3, x,
                                 m, sigma, epsilon, kij)
    bubble = bubble_point(110.0, x, m, sigma, epsilon, masses, kij)

Inspect `converged` before using results. Invalid input raises an argument or domain error. Unsuccessful state and bubble solves return `converged=false`, a message, and NaN numerical outputs.

## Inputs and units

Temperature is K; pressure is Pa; density is mol/m3. Segment count `m` is positive and need not be integral. `sigma_A` is in angstrom, `epsilon_K` is epsilon/k in K, and molar masses are in g/mol. Component order must be consistent. Mole fractions must be finite, nonnegative, and sum to one within 1e-10; rounding deviations inside this tolerance are normalized. `kij` must be finite, symmetric, and have a zero diagonal.

The gas constant is exactly the requested `R = 8.31446261815324 J/(mol K)`. Avogadro's constant is `6.02214076e23 mol^-1`; one angstrom is `1e-10 m`. Thus molecular number density in angstrom^-3 is molar density multiplied by `6.02214076e-7`. The corresponding Boltzmann constant is R/N_A. Mixing parameters remain fixed during temperature differentiation.

## Outputs and reference conventions

`evaluate_state` returns density, total compressibility factor Z, residual Helmholtz energy, residual enthalpy, entropy, logarithmic fugacity coefficients, and convergence status. Additional outputs include mass density, packing fraction, residual Gibbs energy, residual chemical potentials divided by RT, pressure derivatives, thermal expansion, and the pressure residual.

`Sres_J_mol_K` follows the supplied public table: entropy relative to an ideal gas at the same temperature and molar density. With a = Ares/(RT), it is

    Sres_VT = -R * (a + T * da/dT at fixed molar density and composition).

The same-pressure ideal-gas reference in Gross and Sadowski equation A.48 is also returned:

    Sres_PT_J_mol_K = Sres_J_mol_K + R * log(Z).

This distinction is necessary to reproduce the supplied public entropy values. For example, the rounded public methane 100-bar row satisfies Sres_VT = (Hres-Ares)/T - R*(Z-1). Residual Gibbs energy satisfies Gres = Hres - T*Sres_PT.

`Hres_J_mol` uses equation A.46, with the derivative taken at fixed molar density. `lnphi` uses equations A.32 and A.33. `Z` includes the ideal contribution; `Z_minus_one` is supplied separately.

`evaluate_pressure` evaluates the homogeneous EOS without imposing stability. Zero density returns P=0, Z=1, and Ares=0. A mathematically valid fixed-density calculation can have negative pressure.

## Phase and equilibrium behavior

For `evaluate_state`, `"vapor"` selects the lowest-density mechanically stable pressure root and `"liquid"` the highest-density root. `"stable"` minimizes homogeneous molar Gibbs energy over those roots. A single available root is returned for every phase choice. This selection does not perform a mixture flash or certify stability against changes in composition.

Density solving first locates spinodals, then uses safeguarded Newton iterations within pressure brackets. Positive local derivative minima are refined to help resolve narrow near-critical intervals. The packing domain ends just below pi/(3*sqrt(2)). Root tolerance combines a relative pressure criterion with a floating-point roundoff allowance.

`bubble_point` solves equality of both component fugacities with fixed liquid composition. Pressure uses a logarithmic coordinate and vapor composition a logistic coordinate. Damped Newton iterations and several EOS-derived initial estimates are used. Pure-composition endpoints use pure saturation. Identical-phase solutions are rejected. Above critical conditions, near numerically unresolved critical points, or on failed iterations, the function reports failure; it does not substitute a single-phase result.

Association, polar interactions, solid thermodynamics, and ideal-gas heat-capacity correlations are outside this project's scope.

## Migration and checks

The implementation consolidates the duplicated density/packing-fraction EOS into one thermodynamic kernel. Forward differentiation computes composition and temperature derivatives directly from Helmholtz energy. This includes the direct chain-composition term omitted from printed equation A.35. The squared denominator in A.7 and inverse compressibility correction in A.11 are retained. Residual enthalpy uses the reduced Helmholtz derivative at fixed density, correcting the legacy optional enthalpy path.

The legacy database dependency, saved mutable state, console formatting library, and process-terminating error handling are replaced with explicit parameters, local calculation contexts, and structured results. Mixture mass density uses mole-fraction-weighted molar mass.

Run the included checks with:

    julia --project=. test/runtests.jl

The checks cover all 20 supplied public states, EOS/energy identities, a fixed-density temperature derivative, permutation invariance, dilute limits, input rejection, and binary fugacity equality. Reference rows are used only in tests.

Sources: Gross and Sadowski, *Industrial & Engineering Chemistry Research* 40 (2001), 1244–1260, DOI 10.1021/ie0003887; Daniel Cordier's supplied PC-SAFT Titan source; and Cordier et al. (2021), *Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers*. The example parameters are the supplied Titan fixture.

Finalization note: the manifest is `submission.toml` and entry file is `src/TitanPCSAFT.jl`. Reasoning-based self-review checked equations, derivative constraints, SI conversions, entropy references, branch selection, endpoint handling, and failure propagation. No compilation or runtime tests were performed in this frozen tool-free attempt; the executable self-checks are included for subsequent use.
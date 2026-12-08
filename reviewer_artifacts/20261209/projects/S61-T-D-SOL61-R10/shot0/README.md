# PCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one or two components. The runtime uses Julia Base only. Association, polar terms, mixture flashes, and compound-name databases are outside scope.

## Usage

From the project directory:

    include("src/PCSAFT.jl")
    using .PCSAFT

    x = [0.2, 0.8]
    m = [1.2414, 1.0000]
    sigma = [3.2992, 3.7039]
    epsilon = [89.2230, 150.0300]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    state = evaluate_state(90.0, 150000.0, x, m, sigma,
                           epsilon, mass, kij, "liquid")
    if state.converged
        pressure = evaluate_pressure(90.0, state.rho_mol_m3,
                                     x, m, sigma, epsilon, kij)
    end

    bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

All vectors use the same component order. Pure-fluid calculations use length-one vectors and a 1-by-1 zero interaction matrix. Bubble calculations require two parameter entries; zero-fraction endpoints use pure-fluid saturation.

Temperatures are K, pressures Pa, densities mol/m3 or kg/m3, energies J/mol, and entropies J/(mol K). Input segment diameters are angstrom and input molar masses are g/mol. Composition must be nonnegative and sum to one, allowing a normalization tolerance of 1e-10. Parameters m, sigma, epsilon/k, and molar mass must be finite and positive. The interaction matrix must be finite, symmetric, and have zero diagonal.

The constants are R = 8.31446261815324 J/(mol K) and N_A = 6.02214076e23 mol^-1. Molecular number density in angstrom^-3 is molar density times N_A times 1e-30. Interaction parameters are held fixed during differentiation.

## Outputs and conventions

`evaluate_state` returns the required molar density, Z, residual Helmholtz energy, residual enthalpy, residual entropy, `lnphi`, and `converged`. Additional outputs include mass density, packing fraction, reduced residual chemical potentials, computed EOS pressure, and pressure-reference residual entropy.

Let a denote Ares/(RT). Enthalpy uses the temperature derivative at fixed molar density and composition:

    Hres/(RT) = Z - 1 - T * da/dT

The supplied public entropy values use the ideal gas at the same temperature and density. Accordingly:

    Sres_J_mol_K = -R * (a + T * da/dT)
    Sres_PT_J_mol_K = Sres_J_mol_K + R * log(Z)

The second value uses the same-temperature, same-pressure ideal-gas reference in Gross–Sadowski equation A.48. Fugacity coefficients use equation A.32 and unconstrained composition derivatives at fixed molecular number density.

`"vapor"` selects the lowest-density mechanically stable pressure root; `"liquid"` selects the highest-density root. A single available root is returned for either selector. `"stable"` selects the lowest homogeneous Gibbs energy among mechanically stable roots at the supplied composition. It does not solve phase splitting into different compositions.

Density solving searches the physical packing interval up to pi/(3*sqrt(2)). Stationary points separate increasing pressure branches; bracketed Newton refinement solves each candidate branch. Root tolerances account for both target pressure and floating-point cancellation on the RT*rho pressure scale. At fixed pressure, reported Z satisfies P = rho*R*T*Z.

`evaluate_pressure` evaluates the EOS directly, including metastable or unstable densities inside the packing interval. Zero density returns P=0, Z=1, and Ares=0. A finite result does not assert phase stability.

The binary bubble solver equates both component fugacities using log pressure and vapor-composition odds. It uses damped Newton iteration, multiple initial guesses, and EOS-derived pure saturation estimates. Success requires logarithmic fugacity residuals below 2e-8 and distinct phase densities. Near a critical endpoint, coincident phases or an unresolved solution return `converged=false`.

Invalid inputs raise clear exceptions. Numerical failures return `converged=false` and an explanatory `message`, or raise an explicit numerical-range error. Check convergence before using returned values.

## Self-checks

Run:

    julia --project=. test/runtests.jl

Alternatively, use Julia's standard package test command. No nonstandard packages are needed.

Tests include all 20 supplied public states with rounding-aware tolerances, fixed-density pressure derivatives, fixed-density temperature derivatives, chemical potentials from total Helmholtz energy, component permutation, ideal-gas limits, invalid inputs, and N2/CH4 bubble fugacity equality. Public reference values reside only in test fixtures and are not consulted by the runtime.

## Scientific basis

Equations and universal coefficients follow Gross and Sadowski, *Industrial & Engineering Chemistry Research* 40 (2001), 1244–1260, DOI 10.1021/ie0003887, especially Appendix A and Table 1. The supplied Daniel Cordier Titan Fortran implementation and Cordier et al. (2021) provide migration context and example parameters.

The implementation retains the squared contact-function denominator, reciprocal C1, negative derivative C2, and the explicit chain-composition derivative required by differentiating equation A.4. Temperature derivatives use fixed density rather than the legacy constant-pressure perturbation. No unfinished association code or empirical ideal-gas heat-capacity adjustments are included.

Submission entry: `submission.toml` identifies `src/PCSAFT.jl`, module `PCSAFT`, and all three public functions. Equation, interface, unit, and derivative conventions were reviewed by reasoning. The included executable self-checks were not run in the tool-free delivery environment; compilation and numerical validation remain unverified.
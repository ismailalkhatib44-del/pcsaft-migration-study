# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for pure fluids and binary mixtures. It uses explicit component parameters and Julia standard libraries. Julia 1.9 or later is required.

From the project directory, run:

    julia --project=. examples/titan.jl
    julia --project=. -e 'using Pkg; Pkg.test()'

Load with `using TitanPCSAFT`, or directly include `src/TitanPCSAFT.jl` and use `.TitanPCSAFT`.

For example:

    using TitanPCSAFT
    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    masses = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    state = evaluate_state(298.15, 2e6, x, m, sigma, epsilon,
                           masses, kij, "stable")
    pressure = evaluate_pressure(298.15, state.rho_mol_m3,
                                 x, m, sigma, epsilon, kij)
    bubble = bubble_point(110.0, x, m, sigma, epsilon, masses, kij)

All interfaces return named tuples. Access results through properties such as `state.Z`, `state.lnphi`, and `bubble.y_vapor`. Check `bubble.converged` before using bubble outputs.

Inputs use K, Pa, mol/m3, and g/mol for the explicitly named molar-mass argument. Segment diameter is in angstrom; segment energy is epsilon/k in K. Output mass density is kg/m3, energies are J/mol, and entropy is J/(mol K). Constants are R = 8.31446261815324 J/(mol K), N_A = 6.02214076e23 mol^-1, and one cubic angstrom = 1e-30 m3. Internally, number density is molecules per cubic angstrom.

The mixing rules are sigma_ij = (sigma_i + sigma_j)/2 and epsilon_ij/k = sqrt(epsilon_i/k * epsilon_j/k)*(1-kij). The supplied interaction matrix is constant with temperature. No compound database, name recognition, association, polar correction, or fitted ideal-gas heat capacity is used.

`evaluate_state` returns molar and mass density, total Z, residual Helmholtz energy, residual enthalpy, residual entropy, fugacity coefficients and their logarithms, and convergence diagnostics. Z includes the ideal-gas contribution; it is not Z-1.

The contract field `Sres_J_mol_K` follows the supplied public table's same-temperature, same-density ideal-gas reference:

    a = Ares/(R*T)
    Hres/(R*T) = -T*(partial a/partial T)_rho,x + Z - 1
    Sres_J_mol_K/R = -a - T*(partial a/partial T)_rho,x

The table's entropy values imply this convention through Sres = (Hres-Ares)/T - R*(Z-1). For the same-pressure ideal-gas reference in Gross and Sadowski Eq. A.48, use the additional field `Sres_PT_J_mol_K`, which adds R*log(Z). `Gres_J_mol` uses the same-pressure reference and equals Ares + R*T*(Z-1-log(Z)).

Vapor selects the lowest mechanically stable density root; liquid selects the highest. If only one stable root exists, both selectors return that root. Stable selects the minimum homogeneous Gibbs energy among roots at the supplied composition. This selection does not perform a global mixture phase-stability or flash calculation.

The density solver partitions the isotherm at numerically located spinodals and uses safeguarded Newton and bisection iterations. The search covers packing fractions below pi/(3*sqrt(2)), the closest-packing bound stated in the paper. Very narrow features near critical points can evade the finite spinodal grid.

Bubble calculations solve pressure and component chemical-potential equality simultaneously in logarithmic phase densities and vapor composition. Generic multiple initializations are used. Acceptance requires positive pressure, distinct densities, positive isothermal pressure derivatives, the liquid and vapor outer roots, and small residuals. Pure binary endpoints use a saturation calculation. A failed search, including a state without vapor-liquid coexistence, returns `converged=false` and NaN outputs. Near-critical and extreme-parameter calculations may fail explicitly rather than return a spurious equal-density solution.

Invalid dimensions, nonfinite or nonpositive parameters, invalid phase selectors, asymmetric interaction matrices, and invalid compositions raise clear exceptions. Compositions must sum to one within 1e-10; only that small rounding discrepancy is normalized. Fixed-density evaluation permits zero density and returns its exact vacuum limit. It also permits negative calculated pressures as raw EOS results. Homogeneous state inputs require positive pressure.

The scientific kernel follows Gross and Sadowski, “Perturbed-Chain SAFT,” Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887, particularly Appendix A and Table 1. The Titan example parameters come from the supplied Cordier material and frozen parameter files.

The migration consolidates the duplicated Fortran pressure kernels, removes saved mutable state and database dependencies, and replaces program termination with exceptions or convergence reports. Scalar forward differentiation of the reduced Helmholtz expression supplies composition and constant-density temperature derivatives. It includes the explicit chain derivative -(m_k-1)*log(g_kk), omitted in the printed Eq. A.35 but retained in Cordier's corrected code. The squared contact denominator, reciprocal C1, negative C2 sign, and mole-fraction-weighted mass conversion are preserved. Moment-ratio algebra and log1p make the dilute Helmholtz limit regular. The unfinished association routine and empirical solid/ideal-gas heat-capacity utilities are outside the submission scope.

The included self-tests cover all 20 disclosed density/caloric rows, six fugacity rows, nine bubble points, pressure round trips, independent finite-difference thermodynamic identities, component permutation, the vacuum limit, and input validation. Reference values are confined to tests.

Submission manifest: `submission.toml`. Entry file: `src/TitanPCSAFT.jl`. A reasoning-based review checked units, coefficient transcription, derivatives, entropy conventions, root selection, phase-equilibrium equations, validation, and submission structure. No compilation or tests were executed in the frozen tool-free attempt; the tests are supplied for the runner.
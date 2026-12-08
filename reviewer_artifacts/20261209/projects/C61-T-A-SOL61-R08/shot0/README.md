# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for pure fluids and binary mixtures. Inputs are explicit component parameters. Only Julia standard libraries are used.

Load with `julia --project=.`, then `using TitanPCSAFT`. The evaluator entry points are declared in `submission.toml`; the entry file is `src/TitanPCSAFT.jl`.

Example:

    using TitanPCSAFT
    x = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    s = evaluate_state(298.15, 8e6, x, m, sigma, epsilon, mass, kij, "stable")
    p = evaluate_pressure(298.15, s.rho_mol_m3, x, m, sigma, epsilon, kij)
    b = bubble_point(110.0, [0.2, 0.8], m, sigma, epsilon, mass, kij)

All functions return named tuples. Check `converged` before using a solution. Bubble failure returns `converged=false` and NaN result fields. Invalid inputs and unavailable homogeneous density roots raise descriptive errors.

Inputs use K, Pa, mol/m3, segment diameter in angstrom, segment energy divided by Boltzmann's constant in K, and molar mass in g/mol. Outputs use SI, including optional mass density in kg/m3. Compositions must be nonnegative and sum to one within 1e-8; accepted rounding discrepancies are normalized. `kij` must be finite, symmetric, and have zero diagonal. All component parameters, temperatures, input pressures, and input densities must be finite and positive.

The gas constant is exactly the contract value, `R = 8.31446261815324 J/(mol K)`. Avogadro's constant is `6.02214076e23 mol^-1`; Boltzmann's constant is computed as `R/N_A`. An angstrom is `1e-10 m`.

`Z` is the full compressibility factor, including the ideal contribution of one. `Ares_J_mol` denotes residual molar Helmholtz energy at the same temperature and density as the ideal gas. `Hres_J_mol` uses the temperature derivative of reduced Helmholtz energy at fixed density and composition.

The supplied EgiChem entropy values use the same-temperature, same-density ideal-gas reference. Accordingly, `Sres_J_mol_K = -R*(a + T*da/dT)` follows that convention. The additional `Sres_PT_J_mol_K` uses the same-temperature, same-pressure reference from Gross and Sadowski A.47–A.48 and adds `R*log(Z)`. `Gres_J_mol` and fugacity coefficients use the same-temperature, same-pressure reference.

`"vapor"` selects the lowest mechanically stable density root; `"liquid"` selects the highest. When only one such root exists, both select it. `"stable"` selects the minimum homogeneous Gibbs energy among these roots at the specified composition. This is a homogeneous volume selection, not a complete mixture flash or a test against every possible composition split.

The pressure solver locates pressure extrema and brackets density roots between them. Bubble calculations solve pressure equality and component chemical-potential equality with bounded steps and backtracking, preserving distinct mechanically stable phases. Pure binary endpoints are supported. Difficult near-critical states may fail explicitly; extrema narrower than the numerical scan can require further refinement. The packing fraction must remain below the close-packing bound `pi/(3sqrt(2))`.

The Helmholtz expression and universal coefficients follow Gross and Sadowski (2001), DOI 10.1021/ie0003887, Table 1 and Appendix A. Mixing uses arithmetic mean segment diameters and `sqrt(epsilon_i*epsilon_j)*(1-kij)`. Composition and temperature derivatives use an internal scalar forward derivative. Differentiation includes the chain logarithm's explicit composition term omitted from printed A.35. The hard-sphere contact function uses the squared denominator in A.7. Temperature derivatives keep density fixed and differentiate reduced, rather than dimensional, Helmholtz energy. This corrects the legacy optional enthalpy path. No parameter database, tuned ideal-gas heat-capacity correlation, unfinished association routine, or console-formatting library is required.

The original Titan source is attributed to Daniel Cordier. The retained numerical model is supported by Gross and Sadowski (2001) and the supplied Cordier et al. (2021) Titan study. Association, polar interactions, solid heat capacities, and absolute heat capacities are outside this project's specified scope.

Run the included checks with `julia --project=. test/runtests.jl`. They cover all 20 disclosed density/caloric rows, six fugacity rows, nine bubble rows, input rejection, and independent finite-difference thermodynamic identities. Reference values appear only in tests.

Finalization note: `submission.toml` identifies `src/TitanPCSAFT.jl` and all three required interfaces. A reasoning-based review checked coefficient indexing, units, dilute-limit algebra, composition derivatives, entropy references, root selection, and bubble residuals. Compilation and numerical execution were unavailable in the frozen tool-free attempt; the included tests have not been run.
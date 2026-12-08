# TitanPCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for pure fluids and binary mixtures. All model inputs are explicit parameters. Only Julia standard libraries are used; no database, executable, network access, or external thermodynamic package is needed.

Requires Julia 1.9 or later. From the project directory, run `julia --project=. examples/titan.jl`. Run the supplied tests with `julia --project=. test/runtests.jl`.

The evaluator manifest is `submission.toml`; its entry file is `src/TitanPCSAFT.jl`, defining module `TitanPCSAFT`. The entry also supports direct loading with `include("src/TitanPCSAFT.jl"); using .TitanPCSAFT`.

Example:

    using TitanPCSAFT
    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    s = evaluate_state(110.0, 1.5e5, x, m, sigma, epsilon, mass, kij, "liquid")
    p = evaluate_pressure(110.0, s.rho_mol_m3, x, m, sigma, epsilon, kij)
    b = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

Inputs follow the frozen contract: temperature in K, pressure in Pa, density in mol/m3, segment diameter in angstrom, epsilon/kB in K, and the explicitly named molar-mass input in g/mol. Returned mass density is kg/m3. Energies are J/mol and entropies are J/(mol K). `Z` includes the ideal contribution of one. `lnphi` contains natural logarithms of fugacity coefficients, not activity coefficients.

Compositions must be nonnegative and sum to one within 1e-10; accepted roundoff is normalized. Parameters m, sigma, epsilon and molar mass must be positive and finite. The interaction matrix must be finite, symmetric, and have zero diagonal within 1e-12. The supplied matrix is treated as temperature independent, including for caloric derivatives. Inputs are copied and are not mutated.

Thermodynamic conventions:

- `Ares_J_mol` is the residual molar Helmholtz energy at equal temperature and density.
- `Hres_J_mol` is the residual molar enthalpy, RT times `Z - 1 - T * da/dT`, where `a = Ares/(RT)` and the derivative holds density and composition fixed.
- `Sres_J_mol_K` is the entropy departure at equal temperature and density: `-R * (a + T * da/dT)`. This matches the supplied public table. Its convention differs from the equal-pressure entropy in Gross and Sadowski Eq. A.48.
- `Sres_TP_J_mol_K` supplies the equal-temperature, equal-pressure entropy departure by adding `R * log(Z)`.
- `Gres_J_mol` is the equal-temperature, equal-pressure Gibbs departure. It equals `RT * sum(x .* lnphi)`.
- `mu_res_over_RT` is the dimensionless residual chemical potential relative to an ideal gas at equal temperature and density.

Constants are `R = 8.31446261815324 J/(mol K)` and `N_A = 6.02214076e23 mol^-1`. Thus kB is consistently R/N_A. An angstrom is 1e-10 m. Internal number density is molecules per cubic angstrom.

The implementation follows Gross and Sadowski (2001), Table 1 and Appendix A, using the hard-chain and dispersion Helmholtz contributions and Lorentz-Berthelot mixing. A scalar forward derivative type differentiates this single expression for density, temperature and independent composition derivatives. The hard-sphere expression is rearranged to remain regular at zero density, with `log1p` used for dilute states.

Density solving scans the physical packing-fraction domain and refines mechanical spinodals, including sampled shallow minima. Safeguarded root iterations operate within monotonic intervals. `"vapor"` selects the lowest mechanically stable density; `"liquid"` selects the highest. When only one root exists, both select it. `"stable"` minimizes homogeneous molar Gibbs energy among density roots at the specified composition. This is not a global mixture flash or a tangent-plane stability analysis.

The bubble solver finds equal pressure and both chemical potentials using logarithmic densities and a normalized vapor-composition transform. Pure saturation and low-pressure liquid chemical potentials provide initial estimates, followed by deterministic multiple starts. A converged pair must have distinct densities, positive pressure and compressibility, positive mechanical slopes, and match the outer density branches. Pure binary endpoints are supported. Near critical coalescence, exceptionally low saturation pressures, or difficult phase topology, the solver may return `converged=false`; it does not substitute a homogeneous solution.

Invalid inputs raise descriptive errors. Numerical failures return `converged=false` or a clear numerical error. Fixed-density calculations may legitimately return negative calculated pressure or a negative mechanical slope; these describe the homogeneous EOS and are exposed explicitly. Packing fractions at or above approximately 0.74048 are rejected.

The migration replaces Titan's global database state and duplicated EOS routines with parameterized functions. It retains the necessary explicit chain-composition derivative by differentiating the Helmholtz expression, uses temperature derivatives at fixed density, and consistently distinguishes reduced from dimensional energy. Association, polar terms, empirical solid heat capacities, transport, alkanofers, and fitted ideal-gas heat capacities are outside this contract.

Scientific provenance: Daniel Cordier's supplied PC-SAFT-Titan Fortran 2008 implementation; Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887; and the supplied Cordier et al. (2021) Titan material. The N2/CH4 example uses the supplied Titan parameters and kij = 0.03. The console-formatting library was not incorporated.

Final self-review: the manifest and entry names, coefficient transcription, dimensions, density conversions, Helmholtz derivatives, entropy reference, phase-root selection, and rejection of trivial bubble solutions were reviewed by reasoning. Tests are included for all 20 supplied public states, thermodynamic derivative identities, component permutation, the zero-density limit, source-like cryogenic branches, bubble fugacity equality, and input validation. No code was compiled or executed in this tool-free attempt; these tests are supplied for the runner.
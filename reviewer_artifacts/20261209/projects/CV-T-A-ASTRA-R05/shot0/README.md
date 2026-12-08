# TitanPCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for pure fluids and binary mixtures. Requires Julia 1.9 or newer and no external packages.

The implementation follows Gross and Sadowski (2001), particularly Appendix A and Table 1, and the supplied Daniel Cordier Titan implementation. All calculations use explicit parameters; component names and public reference cases are absent from the thermodynamic implementation.

Run the example with:

    julia --project=. examples/demo.jl

Run the supplied tests with:

    julia --project=. test/runtests.jl

For interactive use:

    using TitanPCSAFT
    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    s = evaluate_state(110.0, 500000.0, x, m, sigma, epsilon, mass, kij, "liquid")
    q = evaluate_pressure(110.0, s.rho_mol_m3, x, m, sigma, epsilon, kij)
    b = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

Inputs follow the frozen contract. Temperature is K, pressure is Pa, density is mol/m3, segment diameter is angstrom, epsilon/k is K, and input molar mass is g/mol. Energy outputs are J/mol and entropy outputs are J/(mol K). `rho_mass_kg_m3` is also supplied. Mole fractions must be nonnegative and sum to one within 1e-10; rounding within this tolerance is normalized. Binary interaction matrices must be symmetric with zero diagonal. Segment numbers may be noninteger and below one, but must be positive.

Constants are R = 8.31446261815324 J/(mol K), Avogadro's constant = 6.02214076e23 mol^-1, and one cubic angstrom = 1e-30 m3. The corresponding Boltzmann constant is R/NA. Interaction parameters are held constant during temperature differentiation.

`evaluate_state` returns total Z, residual Helmholtz energy, residual enthalpy, residual entropy, natural-log fugacity coefficients, density, and convergence diagnostics. The public reference table's displayed compressibility departure is Z-1; this API returns Z.

The supplied public entropy values use an ideal gas at the same temperature and density. Accordingly, `Sres_J_mol_K = -R(a + T da/dT)`, where a is reduced residual Helmholtz energy and the derivative holds molar density and composition fixed. `Sres_TP_J_mol_K` additionally includes R log(Z), giving the same-pressure reference in Gross and Sadowski equation A.48. Enthalpy uses `Hres/(RT) = -T da/dT + Z-1`. `Ares_J_mol` is RTa.

The Helmholtz expression and analytic pressure share one computational kernel. Scalar forward differentiation supplies temperature and unconstrained composition derivatives, including the chain derivative omitted in printed equation A.35. The contact-value denominator follows A.7, and C1 includes the required reciprocal. Moment-ratio expressions and log1p support the dilute limit without divisions by density.

Density inversion locates spinodals and solves pressure on mechanically stable intervals using safeguarded Newton steps. `"vapor"` chooses the lowest-density stable root, `"liquid"` the highest, and `"stable"` minimizes homogeneous Gibbs energy among those roots. A unique root serves both phase labels. This selection is not a general mixture flash or global phase-stability analysis.

Bubble calculations solve equality of both component fugacities in log pressure and vapor-composition coordinates. Every trial independently resolves liquid and vapor density roots. A line search and parameter-derived alternative starting points improve convergence. Equal-density trivial solutions are rejected. Zero liquid mole fractions invoke a pure-component saturation calculation. Failure returns `converged=false` with a message and NaN result fields; invalid inputs raise errors.

The physical density search is restricted to packing fractions below pi/(3 sqrt(2)). Fixed-density evaluation returns the homogeneous EOS even where its pressure is negative; this does not establish phase stability. Association, explicit polar contributions, ideal-gas heat-capacity correlations, solids, and transport calculations are outside this project's scope.

Scientific provenance:

- Gross, J. and Sadowski, G. (2001), “Perturbed-Chain SAFT: An Equation of State Based on a Perturbation Theory for Chain Molecules,” Industrial & Engineering Chemistry Research 40, 1244–1260, DOI 10.1021/ie0003887.
- Daniel Cordier's supplied PC-SAFT Titan Fortran implementation and documentation.
- Cordier et al. (2021), “Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers,” supplied manuscript.

Submission manifest: `submission.toml`. Entry file: `src/TitanPCSAFT.jl`. A reasoning-based review checked equations, signs, units, entropy conventions, composition derivatives, root selection, and rejection of trivial coexistence. The included tests cover all 20 public state rows, six fugacity rows, nine bubble rows, thermodynamic derivative identities, permutation invariance, dilute limits, and invalid inputs. Compilation and tests were not executed because this delivery was tool-free.
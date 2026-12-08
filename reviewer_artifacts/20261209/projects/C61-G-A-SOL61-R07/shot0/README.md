# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation for one or two components. The implementation uses Base Julia only. The regression suite uses the standard-library Test module.

The interoperability manifest is `submission.toml`; its entry file is `src/PCSAFT.jl`, defining module `PCSAFT`.

Run from the project directory with `julia --project=.` and load `using PCSAFT`. Alternatively, include `src/PCSAFT.jl` and use `.PCSAFT`.

Example:

    using PCSAFT
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    s = evaluate_state(298.15, 2e6, [0.5, 0.5],
                       m, sigma, epsilon, mass, kij, "stable")
    s.converged || error(s.message)
    fugacity_coefficients = exp.(s.lnphi)

    p = evaluate_pressure(298.15, s.rho_mol_m3,
                          [0.5, 0.5], m, sigma, epsilon, kij)

    b = bubble_point(110.0, [0.5, 0.5],
                     m, sigma, epsilon, mass, kij)
    b.converged || error(b.message)

Temperature is K, pressure Pa, molar density mol/m³, mass density kg/m³, molar energies J/mol, and entropy J/(mol K). Parameter units follow the contract: segment number is dimensionless, `sigma_A` is Å, `epsilon_K` is ε/k in K, and molar mass is g/mol. All vectors use the same component order. Mole fractions must be finite, nonnegative, and sum to one within 1e-8; accepted rounding errors are normalized. `kij` must be finite, symmetric, and have zero diagonal.

Constants are R = 8.31446261815324 J/(mol K), Avogadro's number = 6.02214076e23 mol⁻¹, and k = R/Avogadro's number. One angstrom equals 1e-10 m. Internal number density is molecules/Å³; conversion to molar density is explicit.

`Z` is the total compressibility factor. The public field displayed as Z−1 is therefore compared after adding one. `Ares_J_mol` is RT times the reduced residual Helmholtz energy. `Hres_J_mol` is residual enthalpy relative to the ideal gas at the same temperature.

The supplied public entropy values use an ideal gas at the same temperature and density. Accordingly, `Sres_J_mol_K` equals R(−a−T∂a/∂T). The paper's same-pressure convention is also returned as `Sres_TP_J_mol_K = Sres_J_mol_K + R log(Z)`. `Gres_J_mol` uses the same-pressure reference and satisfies Hres−T Sres_TP = Gres and Gres/(RT) = Σxᵢ lnφᵢ.

Density searches locate pressure turning points, bracket roots, and retain positive-slope branches below the closest-packing limit π/(3√2). `"vapor"` selects the lowest such density, `"liquid"` the highest, and `"stable"` minimizes homogeneous Gibbs energy among these roots at the specified composition. A single available branch may serve both phase selections. This is a homogeneous property calculation, not a global mixture flash or composition-stability analysis.

Bubble calculations solve equality of both component fugacities with normalized vapor composition and distinct liquid/vapor densities. They use calculated fugacities for initialization, damped Newton iterations, and additional model-dependent starts. Binary pure endpoints use a saturation-pressure bracket. Near criticality, absent coexistence, or unsuccessful iteration, the calculation returns `converged=false` and NaN result fields with an explanatory message. Invalid inputs raise clear errors. Fixed-density pressure can be negative or mechanically unstable; successful evaluation is distinguished from mechanical stability by `mechanically_stable`.

The equations follow Gross and Sadowski, Industrial & Engineering Chemistry Research 2001, 40, 1244–1260, DOI 10.1021/ie0003887, especially Appendix A. The A.11 reciprocal correction stated in the supplied source is applied. Universal coefficient precision and the second-order coefficient multipliers are preserved. Pressure is an analytic density derivative of the implemented Helmholtz expression. Temperature and unconstrained composition derivatives use complex-step arithmetic, including at zero component fraction. Association and polar terms are outside scope.

Legacy COMMON storage, fixed array limits, swapped driver arguments, missing caloric return values, and silent density-iteration failures are replaced by explicit inputs, local state, and observable convergence reporting.

Run the included checks with:

    julia --project=. test/runtests.jl

The suite includes all 20 public property states, six fugacity examples, nine bubble examples, entropy/Gibbs identities, a separate numerical Helmholtz density-derivative check, zero-density limits, component permutation, a pure endpoint, and invalid inputs. Reference fixtures are confined to tests and do not select implementation behavior.

Finalization: a reasoning-based review checked equations, coefficient indexing, SI conversions, entropy conventions, unconstrained composition differentiation, phase selection, and convergence reporting. No tools, compilation, or tests were executed in this frozen tool-free attempt; the included checks remain unverified until run.
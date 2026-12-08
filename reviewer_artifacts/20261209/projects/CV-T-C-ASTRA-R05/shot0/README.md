TitanPCSAFT is a self-contained Julia implementation of non-associating PC-SAFT with explicit component parameters. It implements the frozen homogeneous-state, fixed-density-pressure, and binary-bubble interfaces. Only Julia's LinearAlgebra standard library is required.

The manifest is `submission.toml`; its entry file is `src/TitanPCSAFT.jl`, defining module `TitanPCSAFT`. Run examples with `julia --project=. examples/demo.jl`. Run the included tests with `julia --project=. test/runtests.jl`.

Example:

    using TitanPCSAFT
    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    liquid = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon,
                            mass, kij, "liquid")
    @assert liquid.converged
    pressure = evaluate_pressure(90.0, liquid.rho_mol_m3,
                                 x, m, sigma, epsilon, kij)
    bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

Inputs and outputs use K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). The interface explicitly accepts segment diameter in angstrom and molar mass in g/mol. Segment energy is epsilon/k in K. Component vectors and both axes of kij use identical ordering. Compositions must be nonnegative and sum to one within 1e-8; accepted rounding error is normalized without modifying caller data. Parameters must be finite and positive; segment numbers below one are allowed. kij must be finite, symmetric, and have zero diagonal. Supplied kij is held constant when taking temperature derivatives.

Constants are R = 8.31446261815324 J/(mol K), Avogadro's constant = 6.02214076e23 mol⁻¹, and one cubic angstrom = 1e-30 m³. The implied Boltzmann constant is R/N_A. Mathematical pi is Julia's pi.

Residual conventions require care. Ares is the molar Helmholtz departure from the ideal gas at the same temperature and density. Hres is the enthalpy departure at the same temperature, computed as RT[-T*(∂a/∂T)_rho,x + Z - 1], where a = Ares/(RT).

The required `Sres_J_mol_K` follows the supplied public reference table: entropy departure from the ideal gas at the same temperature and density, -R[a + T*(∂a/∂T)_rho,x]. The table's values satisfy this convention, rather than the same-pressure entropy convention. `Sres_TP_J_mol_K` supplies the latter by adding R*log(Z), as in Gross and Sadowski A.47–A.48. `Gres_J_mol` uses the same-temperature, same-pressure reference and satisfies Gres = Hres - T*Sres_TP. `lnphi` is the natural logarithm of the fugacity coefficient, not an activity coefficient. Z includes its ideal-gas value of one.

The EOS uses Gross and Sadowski (2001), Table 1 and Appendix A: temperature-dependent diameters, hard-sphere and hard-chain terms, both dispersion orders, and conventional unlike-segment mixing. Shape-moment ratios and log1p provide a regular zero-density limit. Pressure is analytic. Temperature and unconstrained composition derivatives use complex-step arithmetic on the same Helmholtz expression. Composition derivatives hold molar density fixed, and the explicit chain-composition term omitted from printed A.35 is automatically included.

Density inversion locates spinodals on a combined logarithmic and uniform packing-fraction grid, then solves each increasing pressure branch with safeguarded Newton iterations. Vapor selects the smallest mechanically stable root; liquid selects the largest. Stable selects the minimum Gibbs energy among homogeneous roots at the supplied composition. If only one admissible root exists, all three selections return it. This homogeneous selection does not perform a general mixture flash or global composition-stability test. Packing fractions at or above pi/(3sqrt(2)) are rejected.

Binary bubble calculations solve pressure equality and both component chemical-potential equalities using damped Newton iterations in logarithmic densities and vapor-composition odds. Multiple parameter-based starting points are tried. Final pressure roots, mechanical stability, fugacity equality, and phase separation are independently checked. Pure composition endpoints use a saturation-pressure bracket. A density ratio exceeding 1.001 is required to reject trivial equal-phase solutions. Very near criticality, extremely narrow density branches, or difficult mixtures can therefore return `converged=false`; that result is not proof that coexistence is absent. Association, explicit polar terms, solid phases, transport, and legacy empirical ideal-gas heat capacities are outside this implementation's scope.

Invalid inputs raise descriptive exceptions. Failed searches return required output fields with `converged=false`; callers must check it before using numerical outputs. The homogeneous pressure interface can evaluate negative-pressure regions without claiming stability.

Scientific provenance: Joachim Gross and Gabriele Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887; Daniel Cordier's supplied PC-SAFT-Titan Fortran implementation; and Cordier et al. (2021), “Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers.” The example uses the supplied Titan nitrogen/methane parameters. The Fortran console utilities, saved database state, unfinished association routine, and empirical caloric adjustments are not dependencies.

The migration corrects the legacy pressure-temperature iteration and caloric derivative conventions: enthalpy uses a reduced Helmholtz derivative at fixed density, rather than differentiating dimensional Helmholtz energy along an isobar. Density and energy calculations use the contract's gas constant consistently. All model data and work arrays are local to calls; component names and public case identifiers never enter EOS calculations.

Self-review was reasoning-based under the frozen tool-free envelope. It covered coefficient transcription, unit conversions, derivative constraints, the entropy reference distinction, phase-root selection, and rejection of trivial coexistence solutions. No compilation or tests were executed. Included, unexecuted tests cover all 20 supplied public states, independent thermodynamic identities, dilute limits, composition permutation, chemical-potential derivatives, validation errors, separate cryogenic roots, and binary fugacity equality.
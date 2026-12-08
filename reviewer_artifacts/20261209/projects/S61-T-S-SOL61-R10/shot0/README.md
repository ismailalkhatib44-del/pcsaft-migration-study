TitanPCSAFT implements non-associating PC-SAFT from Gross and Sadowski (2001), including the intended corrections identified in Daniel Cordier's supplied Titan Fortran source. It uses explicit parameters and Julia standard libraries only. Association, polar contributions, parameter databases, and ideal-gas heat-capacity correlations are outside this project's scope.

Use Julia 1.8 or later. From the project directory, start Julia with `julia --project=.` and load `using TitanPCSAFT`. The interoperability manifest is `submission.toml`; its entry file is `src/TitanPCSAFT.jl`.

For a nitrogen/methane mixture:

    using TitanPCSAFT
    m = [1.2414, 1.0000]
    sigma = [3.2992, 3.7039]
    epsilon = [89.2230, 150.0300]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.2, 0.8]
    state = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon,
                           mass, kij, "liquid")
    pressure = evaluate_pressure(90.0, state.rho_mol_m3, x,
                                 m, sigma, epsilon, kij)
    bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)
    bubble.converged || error(bubble.message)

Temperature is K, pressure Pa, molar density mol/m³, mass density kg/m³, energies J/mol, and entropy J/(mol K). Segment diameters are supplied in angstrom, energy parameters epsilon/k in K, and molar masses in g/mol. Compositions must sum to one within 1e-10; only accepted rounding error is normalized. Parameters and input arrays are copied. The homogeneous functions also accept more than two components; the bubble function requires exactly two.

The required `Sres_J_mol_K` follows the frozen public table's entropy convention: the ideal-gas reference has the same temperature and density. This is −R(ares_reduced + T ∂ares_reduced/∂T). The paper's entropy departure at the same temperature and pressure is returned separately as `Sres_PT_J_mol_K = Sres_J_mol_K + R*log(Z)`. This distinction is necessary: the supplied public entropy rows satisfy the former convention. Enthalpy uses the fixed-density derivative from equation A.46. Consequently, the thermodynamic Gibbs identity uses `Sres_PT_J_mol_K`.

The gas constant is exactly 8.31446261815324 J/(mol K), Avogadro's constant is 6.02214076e23 mol⁻¹, and Boltzmann's constant is R/NA. The implementation returns total Z, including its ideal contribution. The public table's displayed Z−1 must have one added before comparison. Interaction parameters are constant during temperature differentiation.

Homogeneous density roots are bracketed between pressure extrema below the closest-packing fraction pi/(3sqrt(2)). Vapor selects the lowest mechanically stable root; liquid selects the highest. With one root, both selections return that root. Stable selects the smallest molar Gibbs energy among homogeneous roots at the supplied composition; it does not perform a mixture flash or global composition stability analysis.

Temperature and unconstrained composition derivatives use complex-step differentiation of the Helmholtz kernel. Pressure follows the analytic density derivative. The implementation retains the direct chain-composition derivative missing from printed equation A.35, the squared contact-function denominator in A.7, and the negative derivative of C1. Dilute-limit formulas avoid divisions by density.

The bubble solver uses fugacity equality, bounded Newton steps, line search, multiple parameter-based starting guesses, and an explicit check against identical phases. Pure-composition endpoints use saturation calculations. A successful result requires distinct densities and a maximum logarithmic fugacity mismatch of 1e-8. Numerical failure or absent coexistence returns `converged=false`, a message, and NaNs. Invalid input raises a clear exception. Extremely close critical coexistence or unusually complicated phase behavior may fail this criterion rather than produce a false success.

Run the supplied checks with `julia --project=. test/runtests.jl`, or use `Pkg.test()`. They cover all 20 frozen public states, pressure round trips, dilute behavior, thermodynamic identities, input rejection, and a Titan binary bubble point. These reference values exist only in tests and never influence calculations.

The frozen tool-free submission received reasoning-based review of coefficients, units, derivative constraints, entropy references, phase selection, and failure handling. No compilation or tests were executed during this attempt.

Scientific provenance: Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887; Daniel Cordier's supplied PC-SAFT-Titan implementation and Cordier et al. (2021), “Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers.” The original console and timing library was not incorporated.
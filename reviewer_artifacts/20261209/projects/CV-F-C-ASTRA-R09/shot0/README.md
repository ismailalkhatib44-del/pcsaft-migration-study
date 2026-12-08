# PCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one or two components, based on Gross and Sadowski (2001), supplied Table 1 and Appendix A. Only Julia standard libraries are used. Component names and reference observations are not used by the implementation.

Run with Julia 1.9 or later:

    julia --project=. test/runtests.jl

Load as a package with `using PCSAFT`, or include `src/PCSAFT.jl` and use `.PCSAFT`. The evaluator interface is declared in `submission.toml`.

Example homogeneous methane state:

    using PCSAFT
    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    mass = [16.0425]
    kij = zeros(1, 1)
    state = evaluate_state(298.15, 1.0e7, [1.0],
                           m, sigma, epsilon, mass, kij, "stable")
    @assert state.converged
    pressure = evaluate_pressure(298.15, state.rho_mol_m3, [1.0],
                                 m, sigma, epsilon, kij)

Example binary propane/hexane bubble point:

    m = [2.0020, 3.0576]
    sigma = [3.6184, 3.7983]
    epsilon = [208.11, 236.77]
    mass = [44.0956, 86.1754]
    kij = zeros(2, 2)
    bubble = bubble_point(300.0, [0.5, 0.5],
                          m, sigma, epsilon, mass, kij)
    @assert bubble.converged

Inputs use K, Pa, mol/m3, and g/mol for the explicitly named molar-mass argument. Segment diameters use angstrom and epsilon/k uses K. Outputs use SI, including kg/m3 for the optional mass density. Mole fractions must be nonnegative and sum to one within 1e-8; only rounding discrepancies are normalized. Parameters must be finite and positive. Fractional segment counts below one are allowed. Interaction matrices must be finite, symmetric, and have zero diagonals.

The gas constant is exactly the contract value, R = 8.31446261815324 J/(mol K). Avogadro's constant is 6.02214076e23 mol^-1. Internal molecular number density in angstrom^-3 equals molar density times N_A times 1e-30. These constants imply k_B = R/N_A.

`Z` is the total compressibility factor, including the ideal contribution. `Ares_J_mol` is the Helmholtz departure from an ideal gas at the same temperature and density. `Hres_J_mol` is the residual molar enthalpy.

**Entropy convention:** `Sres_J_mol_K` is the residual entropy at the same temperature and density. This convention reproduces the supplied public table. Appendix A also gives the pressure-referenced entropy; it is returned separately as `Sres_TP_J_mol_K = Sres_J_mol_K + R*log(Z)`. Consequently, `Gres_J_mol = Hres_J_mol - T*Sres_TP_J_mol_K`, and `sum(x .* lnphi) = Gres_J_mol/(R*T)`.

Pressure uses the analytical density derivative of the residual Helmholtz energy. Temperature and unconstrained composition derivatives use an included forward-mode differentiator. This includes every derivative of the chain term and avoids propagating transcription omissions in the printed derivative equations. The hard-sphere expression is rearranged to remain defined at zero density.

Density solutions are bracketed between numerically located spinodals. `"vapor"` selects the least dense mechanically stable root, `"liquid"` the most dense, and `"stable"` the root with minimum homogeneous Gibbs energy at the specified composition. With one root, all three select it. This homogeneous selection does not perform a mixture flash or a global composition stability analysis.

The bubble solver solves pressure equality and both component fugacity equalities using damped Newton iteration with multiple initializations. It rejects the identical-phase solution, verifies mechanical stability, and checks liquid/vapor density branch selection. Endpoint compositions use pure-fluid saturation. Its finite-difference Jacobian is used only for the coexistence solve; thermodynamic first derivatives are differentiated directly.

Always inspect `converged`. Invalid inputs raise an explanatory error. Unresolved state or bubble calculations return `converged=false` with a message and NaN result fields. Finite-density pressure evaluation can legitimately return negative pressure. Packing fractions at or beyond close packing are excluded. Bubble states with less than 0.01% molar-density separation are deliberately treated as unresolved; highly critical, extremely low-pressure, or unusual multiple-equilibrium cases may also fail to converge. A successful bubble result establishes the reported vapor-liquid equilibrium equations, not absence of competing liquid-liquid phases.

The included tests cover the 20 rounded public states, dimensional validation, the dilute limit, thermodynamic identities, numerical derivative comparisons, component permutation, and bubble equilibrium closure. Public values appear only in the test file.

Submission review: the manifest is `submission.toml`, and the entry file is `src/PCSAFT.jl`. A reasoning-based review checked equations, coefficient transcription, unit conversions, derivative constraints, entropy references, and convergence reporting. No compilation or tests were executed in the tool-free delivery environment; the included checks are provided for execution by the runner.
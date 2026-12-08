# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for explicit one- and two-component parameter sets. It requires Julia 1.8 or newer and no external packages.

Start Julia in this directory with `julia --project=.` and load `using TitanPCSAFT`. The evaluator discovers the three functions through `submission.toml`; the entry file is `src/TitanPCSAFT.jl`.

For the supplied nitrogen/methane example, define:

    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

Evaluate a liquid homogeneous state with:

    s = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon, mass, kij, "liquid")

Check its pressure at the returned density with:

    p = evaluate_pressure(90.0, s.rho_mol_m3, x, m, sigma, epsilon, kij)

Compute a binary bubble point with:

    b = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

Always inspect `b.converged` before using its results. A failed bubble search returns NaN fields and an explanatory message. Homogeneous-state solver failures raise `ConvergenceError`; invalid inputs raise `ArgumentError`.

All external quantities use K, Pa, mol/m3, kg/m3, J/mol and J/(mol K), except segment diameters in angstrom and input molar masses in g/mol. Segment energies are epsilon/k in K. The gas constant is exactly the contract value, 8.31446261815324 J/(mol K). Avogadro's constant is 6.02214076e23 mol^-1; one cubic angstrom is 1e-30 m3. Pressure uses `P = rho_mol_m3 * R * T * Z`.

Compositions must be finite, nonnegative and sum to one within 1e-8; accepted rounding error is normalized on a copy. Zero mole fractions are supported. All component parameters must be positive. Interaction matrices must be finite, symmetric and have zero diagonals within 1e-12. Inputs are never modified.

`"vapor"` selects the lowest mechanically stable density root, `"liquid"` the highest, and `"stable"` the root with the lowest molar Gibbs energy at the specified composition. When only one root exists, both phase labels select it. This is homogeneous root selection, not a multicomponent flash or a global composition-stability analysis. Density searches stay below the segment close-packing fraction pi/(3 sqrt(2)).

`Z` includes the ideal contribution of one. `Ares_J_mol` is residual Helmholtz energy at the specified temperature and density. `Hres_J_mol` is residual enthalpy. To reproduce the supplied public reference convention, `Sres_J_mol_K` is entropy relative to an ideal gas at the same temperature and density. The additional `Sres_PT_J_mol_K` uses the same-temperature, same-pressure ideal reference and equals `Sres_J_mol_K + R*log(Z)`. This distinction follows Gross and Sadowski A.47–A.48. `Gres_J_mol` uses the pressure reference; `lnphi` is the logarithm of the fugacity coefficient.

The implementation follows Gross and Sadowski (2001), DOI 10.1021/ie0003887, using the supplied Titan source as migration context. It retains the hard-chain and dispersion model, temperature-dependent diameter, universal coefficients and conventional mixing rules. Scalar forward differentiation supplies temperature and unconstrained composition derivatives. Spinodal partitioning and safeguarded pressure solves replace unrestricted density Newton iterations. Bubble calculations solve both logarithmic fugacity equalities and reject collapsed equal-density solutions. Very near a critical point, an unresolved phase separation is reported as unsuccessful.

Association and polar terms, compound-name databases, empirical solid heat capacities and the legacy adjusted ideal-gas heat-capacity correlations are outside the frozen contract. No reference-state table is used by the implementation.

Run the included checks with `julia --project=. test/runtests.jl`, or `julia --project=. -e 'using Pkg; Pkg.test()'`. They cover all 20 supplied public states, thermodynamic identities, density round trips, composition permutation, input validation and binary equilibrium.

Delivery note: the manifest is `submission.toml` and the entry file is `src/TitanPCSAFT.jl`. A reasoning-based review checked equations, coefficient signs, units, derivative constraints, entropy references and solver failure paths. Compilation and tests were not executed because this delivery was tool-free; the executable checks are included for the runner.
PCSAFT implements the non-associating Gross–Sadowski equation of state for one or two components using explicit parameters and Julia standard libraries.

Load from the project directory:

    julia --project=.

Then:

    using PCSAFT
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    s = evaluate_state(298.15, 2e6, [0.5, 0.5],
                       m, sigma, epsilon, mass, kij, "stable")
    p = evaluate_pressure(298.15, s.rho_mol_m3, [0.5, 0.5],
                          m, sigma, epsilon, kij)
    b = bubble_point(110.0, [0.2, 0.8],
                     m, sigma, epsilon, mass, kij)

Check `converged` before using results. Failed solutions return `converged=false`, a message, and NaN scalar results. Invalid input dimensions, compositions, units-related positivity constraints, and interaction-matrix symmetry produce clear errors. Mole fractions must sum to one within 1e-8; accepted rounding is normalized internally. Zero mole fractions are supported. Segment numbers may be below one; energy parameters may be zero.

Inputs use K, Pa, mol/m3, and g/mol for the explicitly named molar-mass argument. Segment diameter is in angstrom and epsilon/k is in K. Outputs use mol/m3, kg/m3, J/mol, and J/(mol K). The compressibility output is Z, including its ideal contribution of one. Constants are R = 8.31446261815324 J/(mol K), Avogadro's constant = 6.02214076e23 mol^-1, and Boltzmann's constant = R/Avogadro's constant. Internally, molecular number density is in angstrom^-3.

`Ares_J_mol` is residual Helmholtz energy relative to the ideal gas at the same temperature and molar volume. `Hres_J_mol` is residual enthalpy. The supplied public entropy values use the ideal-gas reference at equal temperature and molar volume: this is returned as `Sres_J_mol_K`. Appendix A's pressure-based entropy departure is also returned, as `Sres_TP_J_mol_K = Sres_J_mol_K + R*log(Z)`. Consequently `Gres_J_mol = Hres_J_mol - T*Sres_TP_J_mol_K`. Fugacity coefficients use the pressure-based convention.

Density selection considers positive mechanically stable roots below the segment close-packing limit. "vapor" selects the lowest-density root; "liquid" selects the highest-density root. If only one root exists, both select it. "stable" selects the root with minimum molar Gibbs energy at the specified composition; this is a homogeneous root comparison, not a general mixture phase-stability analysis.

Bubble calculations solve pressure equality and both component chemical-potential equalities. They use positive density variables, normalized vapor compositions, damped Newton iterations, and an independent density-branch check. Composition continuation from pure coexistence provides additional initialization. Pure fluids, binary endpoints, and identical-component mixtures are supported. A homogeneous solution is rejected as a bubble point. Failure can mean that coexistence is absent or that the numerical search did not resolve it.

The implementation follows the supplied Gross Fortran and Gross–Sadowski 2001 equations: temperature-dependent segment diameters, hard-sphere mixture moments, chain contacts, Lorentz–Berthelot mixing, and both dispersion orders. It retains the full-precision Fortran dispersion coefficients and the corrected inverse in equation A.11. Forward differentiation supplies composition derivatives, fixed-density temperature derivatives, and pressure slopes from the implemented equations. Common density factors are canceled analytically to preserve the zero-density limit. All calculations use local state rather than shared COMMON blocks.

Run the supplied checks with:

    julia --project=. -e 'using Pkg; Pkg.test()'

Tests cover the twenty public density/caloric rows, six mixture fugacity references, nine binary bubble references, input rejection, ideal limits, component permutation, thermodynamic derivative identities, and coexistence residuals. Reference values appear only in tests.

The interoperability manifest is `submission.toml`; the entry file is `src/PCSAFT.jl`. Reasoning-based self-review checked coefficient indexing, the A.11 correction, SI conversions, unconstrained composition differentiation, entropy-reference conventions, density branch selection, and rejection of trivial bubble solutions. No compilation or runtime tests were performed in the frozen tool-free delivery environment.
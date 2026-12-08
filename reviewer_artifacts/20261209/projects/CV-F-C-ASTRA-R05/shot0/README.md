# PCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one or two components, using Gross and Sadowski (2001), Table 1 and Appendix A. No external packages, property databases, or executables are required.

Load with `using PCSAFT` under `julia --project=.`. Alternatively, use `include("src/PCSAFT.jl"); using .PCSAFT`.

Example:

    using PCSAFT
    m = [1.0, 2.0020]
    sigma = [3.7039, 3.6184]
    epsilon = [150.03, 208.11]
    mass = [16.0425, 44.0956]
    kij = zeros(2, 2)
    x = [0.5, 0.5]

    s = evaluate_state(423.15, 8e6, x, m, sigma, epsilon, mass, kij, "stable")
    p = evaluate_pressure(423.15, s.rho_mol_m3, x, m, sigma, epsilon, kij)
    b = bubble_point(250.0, x, m, sigma, epsilon, mass, kij)

Always inspect `converged` before consuming results. Numerical failures return `converged=false`, NaN outputs, and a diagnostic message. Invalid inputs throw an informative exception.

All external quantities use K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K), except the contract's explicit angstrom diameters and g/mol molar-mass inputs. Energy parameters are epsilon/k in K. Constants are R = 8.31446261815324 J/(mol K), exact N_A = 6.02214076e23 mol^-1, and 1 angstrom^3 = 1e-30 m^3.

Compositions must be nonnegative and sum to one within 1e-8; only rounding-level normalization is applied. Parameters and masses must match component order. Segment counts and diameters must be positive. Zero epsilon is supported as a repulsive limit. The interaction matrix must be finite, symmetric, and have zero diagonal. Inputs are copied and are not mutated.

`Z` is the total compressibility factor, including its ideal contribution of one. `Ares_J_mol` is the residual Helmholtz energy relative to an ideal gas at the same temperature and density. Enthalpy uses the ideal-gas enthalpy at the same temperature.

The supplied public entropy rows use the same-temperature, same-density ideal reference:

    Sres_J_mol_K = -R * (a + T * da/dT)

For example, their methane state at 298.15 K and 100 bar satisfies this convention using Hres, Ares, and Z. The paper's equal-pressure entropy convention is separately returned as:

    Sres_TP_J_mol_K = Sres_J_mol_K + R * log(Z)

`Gres_TP_J_mol` and `lnphi` use equal-temperature, equal-pressure ideal references. Thus Gres_TP = Hres - T*Sres_TP = R*T*sum(x .* lnphi). Fugacity is x_i*P*exp(lnphi_i).

The implementation evaluates Helmholtz energy with moment ratios and `log1p` to preserve the dilute limit. Pressure has an analytic density derivative. Temperature and unconstrained composition derivatives use complex-step differentiation of the Helmholtz expression. This includes the explicit chain-composition derivative missing from printed equation A.35; the equations are implemented consistently from A.4.

Density calculations locate spinodals, refine narrow derivative minima, and solve increasing-pressure branches with safeguarded Newton iterations. `"vapor"` selects the smallest mechanically stable density, `"liquid"` the largest, and `"stable"` the lowest homogeneous Gibbs energy at the prescribed composition. When only one root exists, all three selectors return that root. Mixture phase stability against composition changes is not established by this homogeneous calculation.

The binary bubble solver enforces both fugacity equalities, normalizes vapor composition, and rejects coincident-density solutions. It uses EOS pure saturation calculations for initialization, multiple starts, damped Newton steps, and a successive-substitution fallback. Exact pure endpoints are supported. Association, explicit polar terms, global mixture stability analysis, critical-point calculation, and liquid-liquid equilibrium selection are outside scope. Finite scans and local nonlinear solves do not guarantee every solution in critical or strongly nonideal regions; unresolved calculations report failure. Packing fractions must remain below the close-packing bound pi/(3*sqrt(2)).

Run the included tests with:

    julia --project=. test/runtests.jl

Tests cover all 20 supplied public states with tolerances allowing their displayed rounding, pressure closure, Gibbs/fugacity identities, a density derivative check, component permutation, the hard-sphere limit, binary coexistence, pure endpoints, and invalid inputs. Public values appear only in the test file.

Submission entry points are declared in `submission.toml`; the entry file is `src/PCSAFT.jl`. Reasoning-based self-review covered equations, polynomial indexing, units, dilute limits, composition derivatives, entropy conventions, root selection, and solver failure handling. Compilation and tests were not executed in this tool-free attempt.
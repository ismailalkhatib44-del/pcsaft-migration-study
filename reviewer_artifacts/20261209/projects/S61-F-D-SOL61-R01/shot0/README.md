# PCSAFT

Self-contained non-associating PC-SAFT for one- and two-component systems, based on Gross and Sadowski, *Industrial & Engineering Chemistry Research* 40 (2001), 1244–1260, DOI 10.1021/ie0003887. Only Julia standard libraries are used. Component names and public case identifiers occur only in validation fixtures.

The discovery manifest is `submission.toml`. Its entry file is `src/PCSAFT.jl`, module `PCSAFT`, exposing `evaluate_state`, `evaluate_pressure`, and `bubble_point`. Julia 1.9 or later is supported.

All temperatures are K, pressures Pa, molar densities mol/m³, energies J/mol, and entropy J/(mol K). Segment diameters `sigma_A` are Å; `epsilon_K` is epsilon/k in K; input molar masses are g/mol. Optional mass-density outputs are kg/m³. Constants are R = 8.31446261815324 J/(mol K) and the exact Avogadro constant 6.02214076e23 mol⁻¹. Internally, molecular number density in Å⁻³ is molar density times Avogadro's constant times 10⁻³⁰.

Load the package from its directory:

    julia --project=.

Example Julia calls:

    using PCSAFT
    x = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    state = evaluate_state(298.15, 8e6, x, m, sigma, epsilon,
                           mass, kij, "stable")
    pressure = evaluate_pressure(298.15, 3500.0, x, m,
                                 sigma, epsilon, kij)

A binary bubble example:

    bubble = bubble_point(300.0, [0.5, 0.5],
                          [2.0020, 3.0576], [3.6184, 3.7983],
                          [208.110, 236.770], [44.0956, 86.1754],
                          zeros(2, 2))

Inputs must contain one or two components with matching parameter lengths and an appropriately sized symmetric `kij` matrix with zero diagonal. Temperature, prescribed pressure, component parameters, and molar masses must be finite and positive. Fraction entries must be finite and nonnegative and sum to one within 10⁻⁸; this small rounding error is normalized at the interface. Fixed-density pressure permits zero density. Invalid inputs raise descriptive errors. Numerically unsuccessful solves return the required fields with NaNs and `converged=false`. Check that flag before using a result.

The pressure function returns `P_Pa`, `Z`, `Ares_J_mol`, and `converged`, with packing fraction and pressure slope as additional diagnostics. A finite fixed-density EOS evaluation can have negative pressure or a negative slope; its convergence flag describes numerical evaluation.

The state function returns `rho_mol_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`, `lnphi`, and `converged`. It also supplies mass density, residual Gibbs energy, root count, and pressure residual. Vapor selects the lowest-density mechanically stable root; liquid selects the highest. Stable selects the smallest homogeneous molar Gibbs energy among those roots at the specified composition. This selection is not a mixture flash or a global phase-stability analysis.

For reduced residual Helmholtz energy a and its temperature derivative at fixed density and composition, the conventions are:

- Ares = R T a.
- Hres = R T (−T ∂a/∂T + Z − 1).
- Sres(T,P) = R (−T ∂a/∂T − a + ln Z).
- Gres = R T (a + Z − 1 − ln Z).
- ln phi_i = mu_i,res/(R T) − ln Z.

The entropy therefore uses an ideal gas at the same T and P, as in Appendix A.48. Composition derivatives treat fractions as independent before applying the chemical-potential projection. Differentiating the complete chain energy also includes the explicit chain-weight derivative missing from the printed A.35. All derivatives are obtained by an internal second-order differentiation implementation, including temperature-dependent diameters and dispersion energies.

The bubble function returns `P_Pa`, normalized `y_vapor`, `rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`. Pure inputs and binary endpoints use a spinodal-bounded pure saturation calculation. Binary calculations solve pressure and chemical-potential equality with analytic Jacobians, damping, and multiple initial guesses. Acceptance requires distinct phases, positive pressure, positive mechanical slopes, and agreement with the requested density branches. Packing fractions order liquid and vapor during the solve; molecular densities across different compositions need not have the same ordering. Failure, including unresolved critical or difficult equilibria, is reported explicitly. A global convergence guarantee is not claimed.

The physical packing-fraction limit is π/(3√2). The density search stays below it. A density-scaled rewriting of the hard-sphere energy defines the zero-density limit without division by packing fraction.

Run the included self-checks:

    julia --project=. test/runtests.jl

The checks compare the 20 supplied public rows for density, Z, Helmholtz energy, and enthalpy; verify thermodynamic identities and independently differenced derivatives; exercise component permutations, dilute limits, invalid inputs, pure endpoints, and binary bubble fugacity equality.

The public field labelled compressibility factor is Z−1; the reference fixture uses its supplied Z-derived column. The public entropy column is inconsistent with the supplied paper's thermodynamic identities. For example, PUB-01's Ares, Hres and Z imply Sres(T,P) approximately −0.2023 J/(mol K), whereas its table lists −0.1768. Entropy comparisons are reported as discrepancies; the implementation preserves the paper's convention and does not fit these values.

Delivery record: manifest `submission.toml`; entry `src/PCSAFT.jl`. Reasoning-based equation, unit, interface, and solver checks were performed. Compilation and numerical self-checks were not executed under the frozen tool-free delivery envelope.
# PCSAFT

Self-contained non-associating PC-SAFT for one- and two-component systems, based on Gross and Sadowski, *Industrial & Engineering Chemistry Research* 40 (2001), 1244–1260, DOI 10.1021/ie0003887. Only Julia standard libraries are used. Production calculations take explicit parameters; public reference data occur only in tests.

The discovery manifest is `submission.toml`. Its entry file is `src/PCSAFT.jl`, module `PCSAFT`, exposing `evaluate_state`, `evaluate_pressure`, and `bubble_point`. Julia 1.9 or later is supported.

Temperatures are K, pressures Pa, molar densities mol/m³, energies J/mol, and entropy J/(mol K). `sigma_A` is in Å, `epsilon_K` is epsilon/k in K, and input molar masses are g/mol. Mass-density outputs are kg/m³. Constants are R = 8.31446261815324 J/(mol K) and the exact Avogadro constant 6.02214076e23 mol⁻¹. Internal molecular number density in Å⁻³ is molar density times Avogadro's constant times 10⁻³⁰.

Start Julia with `julia --project=.` and use:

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

Inputs must contain one or two components with matching parameter lengths and a symmetric `kij` matrix with zero diagonal. Temperature, prescribed pressure, component parameters, and molar masses must be finite and positive. Composition entries must be finite, nonnegative, and sum to one within 10⁻⁸; this rounding error is normalized at the interface. Fixed-density pressure permits zero density. Invalid inputs raise descriptive errors. Unsuccessful numerical solves return required fields with NaNs and `converged=false`.

The pressure interface returns `P_Pa`, `Z`, `Ares_J_mol`, and `converged`, plus packing fraction and pressure slope. A finite fixed-density evaluation can have negative pressure or slope; its convergence flag describes numerical evaluation.

The state interface returns `rho_mol_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`, `lnphi`, and `converged`. Additional fields include mass density, `Sres_TP_J_mol_K`, residual Gibbs energy, root count, and pressure residual. Vapor selects the lowest-density mechanically stable root; liquid selects the highest. Stable selects the smallest homogeneous molar Gibbs energy among these roots at the specified composition. This is a homogeneous root selection, not a mixture flash.

For reduced residual Helmholtz energy a and its temperature derivative at fixed density and composition:

- Ares = R T a.
- Hres = R T (−T ∂a/∂T + Z − 1).
- Sres_J_mol_K = R (−T ∂a/∂T − a), using the ideal gas at the same T and molar volume.
- Sres_TP_J_mol_K = Sres_J_mol_K + R ln Z, using the ideal gas at the same T and P.
- Gres = R T (a + Z − 1 − ln Z).
- ln phi_i = mu_i,res/(R T) − ln Z.

The disclosed entropy discrepancies arise from these two ideal-gas references. Their differences agree, within displayed rounding, with −R ln Z. The repaired required entropy field therefore returns the fixed-volume residual entropy represented by the supplied public values. Appendix A.47 explicitly relates the two conventions. The same-pressure entropy remains available separately for the identity Gres = Hres − T Sres_TP. The fixed-volume identity is Hres − T Sres = Ares + R T (Z − 1).

Composition derivatives treat fractions as independent before applying the chemical-potential projection. Differentiating the complete chain energy includes the explicit chain-weight derivative missing from printed A.35. An internal second-order differentiation implementation includes temperature-dependent diameters and dispersion energies.

The bubble interface returns `P_Pa`, normalized `y_vapor`, `rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`. Pure inputs and binary endpoints use a spinodal-bounded saturation calculation. Binary calculations solve pressure and chemical-potential equality with analytic Jacobians, damping, and multiple initial guesses. Acceptance requires distinct phases, positive pressure, positive mechanical slopes, and agreement with the requested density branches. Failure is reported explicitly; global convergence is not guaranteed.

The physical packing-fraction limit is π/(3√2). Density searches stay below it. An algebraic rewriting of the hard-sphere energy defines the zero-density limit without division by packing fraction.

Run self-checks with:

    julia --project=. test/runtests.jl

Tests compare all 20 supplied public rows for density, Z, Helmholtz energy, enthalpy, and fixed-volume entropy. They also check both entropy-reference identities, independently differenced derivatives, component permutations, dilute limits, invalid inputs, pure endpoints, and binary bubble fugacity equality. The public displayed compressibility field is Z−1; tests use the supplied Z-derived column.

Delivery record: manifest `submission.toml`; entry `src/PCSAFT.jl`. The entropy-reference correction and related identities were checked algebraically against the supplied equations and disclosed report. Compilation and numerical self-checks were not executed under the tool-free repair envelope.
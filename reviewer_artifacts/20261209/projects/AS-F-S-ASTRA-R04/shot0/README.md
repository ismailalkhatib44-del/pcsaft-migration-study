# PCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one or two components, following Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, Table 1 and Appendix A. Only Julia standard libraries are used.

The interoperability manifest is `submission.toml`; the entry file is `src/PCSAFT.jl`, defining module `PCSAFT`.

## Usage

From this project directory, start `julia --project=.`:

    using PCSAFT

    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    masses = [28.0134, 16.0425]
    kij = [0.0 0.030; 0.030 0.0]
    x = [0.5, 0.5]

    state = evaluate_state(298.15, 8e6, x, m, sigma, epsilon,
                           masses, kij, "stable")
    state.converged
    state.rho_mol_m3
    state.lnphi

    pressure = evaluate_pressure(298.15, 3500.0, x, m, sigma, epsilon, kij)

A binary bubble calculation:

    bubble = bubble_point(
        300.0, [0.4, 0.6],
        [2.0020, 3.0576], [3.6184, 3.7983], [208.110, 236.770],
        [44.0956, 86.1754], zeros(2, 2))

Check `converged` before using results. Failed numerical searches return NaN property fields, `converged=false`, and a message. Invalid input raises an explanatory error.

## Units and conventions

Inputs use K, Pa, mol/m³, angstrom for `sigma_A`, kelvin for `epsilon_K = epsilon/k`, and g/mol for the explicitly named molar-mass argument. Outputs use SI: mol/m³, kg/m³, J/mol and J/(mol K). Composition vectors must sum to one within 1e-8; rounding within this tolerance is normalized. Segment numbers may be positive nonintegers, including values below one.

Constants are R = 8.31446261815324 J/(mol K) and N_A = 6.02214076e23 mol⁻¹. Internal molecular number density in angstrom⁻³ is external molar density times N_A times 1e-30. Binary interaction parameters are temperature independent, symmetric, and have zero diagonal.

`Z` is the full compressibility factor, P/(rho R T), rather than Z−1.

For reduced residual Helmholtz energy a = Ares/(RT), all derivatives below hold molar density and composition fixed:

- `Ares_J_mol = R T a`.
- `Hres_J_mol = R T [-T da/dT + Z - 1]`.
- `Sres_J_mol_K = -R [a + T da/dT]`.
- `Sres_TP_J_mol_K = Sres_J_mol_K + R log(Z)`.
- `Gres_J_mol = R T [a + Z - 1 - log(Z)]`.

The required entropy field uses the same-temperature, same-density ideal-gas reference. This convention matches the supplied public numerical rows. Appendix A.48 instead reports the same-temperature, same-pressure entropy, supplied separately as `Sres_TP_J_mol_K`.

`lnphi` contains natural logarithms of fugacity coefficients at the specified T and P, including the composition derivatives of the complete hard-chain term. Zero mole fractions are supported for homogeneous states, with finite infinite-dilution fugacity coefficients where the EOS is finite.

## Numerical implementation

The kernel implements A.4–A.19 and analytic pressure expressions A.25–A.31. The hard-sphere free energy is rearranged using composition moments to avoid division by density and to preserve the zero-density limit. Temperature and unconstrained composition derivatives use complex-step differentiation of this analytic Helmholtz kernel. This also avoids relying on transcription errors in individual derivative formulas in the supplied paper.

Density searches locate spinodals, refine local extrema of the pressure derivative, and solve on increasing-pressure intervals with safeguarded Newton iteration. Packing fractions are restricted below pi/(3sqrt(2)).

`"vapor"` selects the lowest mechanically stable density root; `"liquid"` selects the highest. If only one stable density root exists, both select it. `"stable"` selects the root with the lowest Gibbs energy at the supplied composition. It does not perform a global mixture-composition stability analysis or a multiphase flash.

Bubble calculations solve equal pressure and both component chemical potentials using bounded, damped Newton iterations from multiple starting states. Pure-component saturation calculations provide initial estimates where available. Accepted results are checked again using the liquid and vapor density branches at a common pressure. Pure composition endpoints are supported. Trivial same-phase solutions are rejected.

There is no guarantee of finding every coexistence branch in pathological parameter sets, extremely close to a critical point, or in systems with competing liquid-liquid equilibria. Such unsuccessful searches are reported explicitly. Fixed-density pressure evaluation can return negative pressure for an EOS continuation; this is not a phase-stability assertion.

## Self-checks

Run:

    julia --project=. test/runtests.jl

The test file includes all 20 supplied public states, pressure/Helmholtz derivative consistency, residual thermodynamic identities, component-order invariance, the dilute limit, phase selection, bubble fugacity equality, and input validation.

Reasoning-based review checked coefficient transcription, angstrom/SI conversion, residual entropy conventions, unrestricted composition derivatives, analytic pressure derivatives, phase-root selection, and rejection of trivial bubble solutions. Compilation and numerical tests were not executed because this submission was prepared under the tool-free delivery restriction.
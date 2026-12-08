# PCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one or two components, following Gross and Sadowski (2001), Table 1 and Appendix A. Only Julia standard libraries are used. Component names and reference cases are absent from the implementation.

The interoperability manifest is submission.toml. The entry file is src/PCSAFT.jl, the module is PCSAFT, and the three exported contract functions are evaluate_state, evaluate_pressure, and bubble_point.

## Usage

From the project directory, start Julia with julia --project=. and enter:

    using PCSAFT
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mw = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.5, 0.5]
    state = evaluate_state(298.15, 8.0e6, x, m, sigma, epsilon, mw, kij, "stable")
    fixed = evaluate_pressure(298.15, state.rho_mol_m3, x, m, sigma, epsilon, kij)
    bubble = bubble_point(110.0, x, m, sigma, epsilon, mw, kij)

Alternatively, include src/PCSAFT.jl and use .PCSAFT. No installation or downloaded parameter database is needed.

All component vectors share the same order. Compositions must be nonnegative and sum to one within 1e-8; rounding within that tolerance is normalized. Parameters m, sigma_A, epsilon_K, and molar_mass_g_mol must be finite and positive. Fractional m below one is supported. The interaction matrix must be finite, symmetric, and have a zero diagonal.

Temperature is K, pressure Pa, molar density mol/m3, and energies J/mol. Segment diameter is supplied in angstrom; epsilon_K is epsilon divided by Boltzmann's constant, in K. Molar masses are supplied in g/mol. The additional mass density output is kg/m3.

## Thermodynamic conventions

Z includes the ideal contribution: P = rho R T Z. Ares is relative to the ideal gas at the same temperature, density, and composition. Hres uses the ideal-gas enthalpy at the same temperature.

Sres_J_mol_K is the residual entropy at the same temperature and density. This convention matches the disclosed numerical entropy references, which satisfy

    Hres - Ares - R*T*(Z-1) = T*Sres

The residual entropy relative to the ideal gas at the same temperature and pressure is separately available as Sres_TP_J_mol_K:

    Sres_TP = Sres + R*log(Z)

Gres_J_mol and phi refer to the same-temperature, same-pressure ideal-gas reference. lnphi is the natural logarithm of phi. No ideal heat-capacity model is required for these residual quantities.

Constants are R = 8.31446261815324 J/(mol K) and N_A = 6.02214076e23 mol^-1. The implied Boltzmann constant is R/N_A. Internal molecular density is rho*N_A*1e-30 in angstrom^-3.

## Numerical behavior

A second-order forward differentiation implementation evaluates derivatives of the complete residual Helmholtz energy. It supplies pressure, caloric properties, composition derivatives, mechanical stability, and the bubble solver's analytic Jacobian. Differentiating the complete chain energy includes the direct composition derivative of the chain coefficient.

Density calculations locate pressure turning points and solve on mechanically stable branches. "vapor" selects the lowest stable density, "liquid" the highest, and "stable" the minimum homogeneous Gibbs energy at the specified composition. In a single-root region all three select that root. This branch selection does not perform a global mixture phase-split or tangent-plane stability calculation.

Fixed-density evaluation can return negative pressure or mechanical instability; these are EOS results, and mechanically_stable identifies the density slope. Zero density returns the ideal dilute limit. Packing fractions at or above the close-packing boundary are rejected.

The binary bubble solver solves equal pressure and both component chemical potentials with multiple initial densities, bounded Newton steps, and a residual-decreasing line search. Pure-composition endpoints solve the active component's saturation equations. Successful results have positive pressure, distinct ordered densities, and mechanically stable phases. Failure returns converged=false with NaN result fields and an explanatory message. Always check converged before using results.

The model omits association and polar contributions. Multiple coexistence branches, exceptionally close critical states, and extreme parameter scales can require a more specialized continuation or global phase-equilibrium method.

## Verification

Run the supplied checks with:

    julia --project=. test/runtests.jl

Tests cover all 20 disclosed density/caloric states, six fugacity references, nine binary bubble references, parameterized derivative identities, the dilute limit, and invalid inputs. Public values occur only in the test file.

This tool-free submission was reviewed by reasoning; compilation and numerical tests were not executed. The review checked the universal coefficients, SI conversion, density and temperature differentiation, complete chain composition derivatives, chemical-potential Jacobian, entropy reference convention, density branch selection, and rejection of collapsed bubble solutions.
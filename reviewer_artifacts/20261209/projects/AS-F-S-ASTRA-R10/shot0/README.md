# PCSAFT

Self-contained, non-associating Gross–Sadowski PC-SAFT for one or two components. Only Julia standard libraries are used. Julia 1.9 or later is required.

The evaluator manifest is `submission.toml`; its entry file is `src/PCSAFT.jl`, module `PCSAFT`.

Run Julia with this directory as the project:

    julia --project=.

Then, for methane at 298.15 K and 1 MPa:

    using PCSAFT
    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    mass = [16.0425]
    state = evaluate_state(298.15, 1e6, [1.0], m, sigma,
                           epsilon, mass, zeros(1,1), "stable")
    @show state.converged state.rho_mol_m3 state.lnphi

Fixed-density pressure:

    result = evaluate_pressure(298.15, 400.0, [1.0],
                               m, sigma, epsilon, zeros(1,1))

Binary bubble point, with explicitly supplied propane/hexane parameters:

    bubble = bubble_point(330.0, [0.5, 0.5],
                          [2.0020, 3.0576], [3.6184, 3.7983],
                          [208.11, 236.77], [44.0956, 86.1754],
                          zeros(2,2))
    @show bubble

An additional pure-fluid interface is available:

    saturation_pressure(150.0, 1.0, 3.7039, 150.03)

## Units and references

External inputs and outputs use K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). Exceptions are the explicitly named inputs `sigma_A` in angstrom and `molar_mass_g_mol` in g/mol. Energy parameters `epsilon_K` mean epsilon divided by Boltzmann's constant, in K.

Constants are R = 8.31446261815324 J/(mol K) and Avogadro's constant = 6.02214076e23 mol⁻¹. Internal molecular number density in angstrom⁻³ is molar density multiplied by Avogadro's constant and 1e-30.

`Z` is the full compressibility factor, including the ideal contribution of one. `Ares_J_mol` is residual Helmholtz energy at equal temperature and density. `Hres_J_mol` is residual enthalpy.

The supplied public reference entropy values use an equal-temperature, equal-density ideal-gas reference. Accordingly:

- `Sres_J_mol_K = -R*(a + T*da/dT)` matches that public convention.
- `Sres_TP_J_mol_K = Sres_J_mol_K + R*log(Z)` supplies the equal-temperature, equal-pressure entropy of Appendix A.48.
- Here `a = Ares/(R*T)` and its temperature derivative holds density and composition fixed.

This distinction is observable in the supplied methane row at 298.15 K and 10 bar: its entropy is approximately -0.2367 J/(mol K), whereas the equal-pressure entropy includes the additional R log(Z) correction.

`lnphi` contains natural logarithms of fugacity coefficients relative to an ideal gas at the same temperature, pressure, and composition.

## Equations and numerical behavior

The implementation uses Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887: Table 1 and Appendix A. Hard-chain and dispersion Helmholtz terms are evaluated directly. Pressure uses their analytic density derivatives. Temperature and unconstrained composition derivatives use complex-step differentiation of the Helmholtz expression.

Deriving composition derivatives directly retains the explicit derivative of the chain-weight factor in A.4. The implementation therefore does not reproduce the omitted explicit logarithmic term in printed A.35. The dispersion derivative is derived from A.10, avoiding the incorrect superscript on printed A.38.

A density-independent moment formulation and `log1p` preserve the zero-density limit. Density searches partition the pressure isotherm at numerically located spinodals and solve within mechanically stable intervals. `"vapor"` chooses the lowest-density root; `"liquid"` chooses the highest-density root. A single root serves either request. `"stable"` minimizes Gibbs energy among the homogeneous roots at the specified composition; it is not a global mixture phase-stability or flash calculation.

Binary coexistence solves pressure equality and both component chemical-potential equalities using damped Newton iterations, multiple initial estimates, and independent final branch checks. Identical-phase solutions are rejected. Endpoint liquid compositions use pure-component saturation.

All parameters are supplied explicitly. No compound database, case matching, association term, or polar term is present. Mole fractions must be nonnegative and sum to one within 1e-8; only rounding-sized normalization is applied. Segment numbers, diameters, energy parameters, and molar masses must be positive. The binary interaction matrix must be finite, symmetric, and have zero diagonal.

Invalid inputs raise clear exceptions. Unsuccessful state or coexistence searches return `converged=false` and a message. Always inspect this flag. Pressure evaluations can legitimately return negative pressures or mechanical instability for a specified homogeneous density.

Searches are bounded below the hard-sphere close-packing limit. Extremely narrow near-critical loops, extreme parameter scales, or coexistence outside the searched fluid branches may produce an unsuccessful calculation. No solid-phase or global multiphase stability analysis is performed.

## Checks

Run the included tests with:

    julia --project=. test/runtests.jl

The tests cover all 20 supplied public states, thermodynamic derivative identities, zero-density behavior, component permutation, identical-component reduction, fugacity derivatives, invalid inputs, and pure/binary coexistence consistency.

This submission was prepared under the tool-free envelope. No compilation or numerical tests were executed. Reasoning-based review checked coefficient transcription, SI conversions, density and temperature derivatives, unconstrained composition differentiation, entropy-reference conventions, root selection, and rejection of trivial coexistence solutions.
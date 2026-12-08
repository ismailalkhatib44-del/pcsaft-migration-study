# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski
(2001) PC-SAFT equation for one or two components. It uses only Julia Base;
the optional tests use the Test standard library.

The discovery manifest is `submission.toml`. The entry file is
`src/PCSAFT.jl`, defining module `PCSAFT`.

Load from the project root with `julia --project=.` and `using PCSAFT`.
Alternatively, call `include("src/PCSAFT.jl")` followed by `using .PCSAFT`.
No installation or network access is needed.

## Example

    using PCSAFT
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mw = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    state = evaluate_state(298.15, 2e6, [0.5, 0.5],
                           m, sigma, epsilon, mw, kij, "stable")
    pressure = evaluate_pressure(298.15, state.rho_mol_m3, [0.5, 0.5],
                                 m, sigma, epsilon, kij)
    bubble = bubble_point(110.0, [0.2, 0.8],
                          m, sigma, epsilon, mw, kij)

Inspect `bubble.converged` before using its pressure and densities.

## Units and conventions

External units are K, Pa, mol/m3, kg/m3, J/mol and J/(mol K).
The explicitly named parameter `sigma_A` is in angstrom;
`epsilon_K` is epsilon divided by Boltzmann's constant, in K.
The interface specifies molar masses in g/mol; mass density includes the
conversion to kg/mol.

Constants are R = 8.31446261815324 J/(mol K) and
N_A = 6.02214076e23 mol^-1. Internally, molecular number density in
angstrom^-3 equals molar density times N_A times 1e-30.

Mole fractions must be finite, nonnegative, and sum to one within 1e-8.
Small normalization roundoff is removed. Zero fractions are supported.
All molecular parameters and molar masses must be finite and positive.
The interaction matrix must be finite, symmetric, and have zero diagonal.
No fluid-name lookup or fitting is performed.

`Z` includes the ideal-gas contribution. The public table's displayed
compressibility field is Z-1.

`Ares_J_mol` is residual Helmholtz energy at the same temperature and
density as the ideal gas. `Hres_J_mol` is residual enthalpy.
`Sres_J_mol_K` uses the same-temperature, same-density ideal-gas entropy
reference. This is the convention represented by the supplied numerical
public table. The additional field `Sres_TP_J_mol_K` is the same-T,P
residual entropy from Appendix A.48:

    Sres_TP = Sres + R*log(Z)

The returned `Gres_J_mol` uses the same-T,P reference.
Both `phi` and its numerically preferable logarithm `lnphi` are returned.
Molar mass affects only the additional `rho_mass_kg_m3` output.

## Methods and limits

The energy is the hard-chain plus dispersion contribution from Appendix A,
with all 42 Table 1 constants. Lorentz–Berthelot combining rules use
epsilon_ij = sqrt(epsilon_i*epsilon_j)*(1-kij).

Pressure is analytic. A small internal forward-mode differentiator computes
temperature and independent composition derivatives of the complete
Helmholtz expression. This includes the explicit composition derivative of
the chain weights in A.4, which is missing from the printed A.35. Independent
composition derivatives are combined using A.33; the differentiated
composition is not renormalized.

The hard-sphere energy is algebraically expressed through density-independent
moment ratios and log1p. This removes divisions by density and provides a
defined zero-density limit.

Density roots are bracketed over packing fractions below pi/(3*sqrt(2)).
A logarithmic dilute grid and a dense grid are supplemented with refined
pressure turning points. Negative-slope roots are excluded. `"vapor"` and
`"liquid"` select the lowest and highest remaining densities; when only one
root exists, both select that root. `"stable"` minimizes homogeneous Gibbs
energy among the roots at the supplied composition. It is not a global
mixture phase-stability or flash calculation.

Binary bubble points solve equality of both component fugacities using
log pressure and vapor-composition logit. Each trial independently solves
liquid and vapor densities. Damped Newton iteration has a scalar
normalization fallback. Pure endpoints use a saturation calculation.
Collapsed single-phase solutions are rejected.

A state calculation that cannot close pressure throws `ConvergenceError`.
An unsuccessful bubble search returns `converged=false`, a message, and
NaN pressure/densities. Failure does not prove that no equilibrium exists.
Extremely narrow near-critical branches, unusual multiple equilibria, and
extreme parameter magnitudes can exceed the finite search resolution.
Association, polar contributions, solids, and ideal-gas caloric properties
are outside scope.

## Verification status

Run `julia --project=. test/runtests.jl` for the supplied self-tests.

Tests cover all 20 public homogeneous states, six fugacity references,
nine bubble references, pressure closure, an independent energy-density
finite-difference check, thermodynamic identities, component permutation,
the zero-density limit, and input rejection.

This submission was prepared without tools, compilation, or execution.
No test-pass claim is made. Reasoning-based self-review checked the
coefficient transcription, SI conversion, density derivative, independent
composition derivatives, entropy-reference distinction, bubble fugacity
equations, and rejection of collapsed phase solutions.

Scientific source: Gross and Sadowski, Industrial & Engineering Chemistry
Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887, especially Table 1
and Appendix A.
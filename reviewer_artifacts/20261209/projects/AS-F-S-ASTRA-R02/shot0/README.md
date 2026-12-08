# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT equation for one or two components. It uses explicit parameters and
Julia Base only. Tests additionally use the Test standard library.

The interoperability manifest is `submission.toml`; the entry file is
`src/PCSAFT.jl`, defining module `PCSAFT`.

From the project directory:

    julia --project=. examples/basic.jl
    julia --project=. -e 'using Pkg; Pkg.test()'

Alternatively, load the entry file directly:

    include("src/PCSAFT.jl")
    using .PCSAFT

Example:

    m = [1.0, 2.0020]
    sigma = [3.7039, 3.6184]
    epsilon = [150.03, 208.11]
    masses = [16.0425, 44.0956]
    kij = zeros(2, 2)

    state = evaluate_state(423.15, 2e6, [0.5, 0.5],
                           m, sigma, epsilon, masses, kij, "stable")

    fixed = evaluate_pressure(423.15, 1000.0, [0.5, 0.5],
                              m, sigma, epsilon, kij)

    bubble = bubble_point(200.0, [0.35, 0.65],
                          m, sigma, epsilon, masses, kij)

All results are NamedTuples. Check `converged` before using results.
Fugacity coefficients are returned as `lnphi`; obtain coefficients with
`exp.(state.lnphi)` when their magnitudes permit.

## Units and references

Temperature is K, pressure Pa, molar density mol/m³, mass density kg/m³,
energy J/mol, and entropy J/(mol K). The input segment diameter `sigma_A`
is in angstrom, energy parameter `epsilon_K` is epsilon/k in K, and input
molar mass is g/mol as specified by the interface.

Constants:

- R = 8.31446261815324 J/(mol K).
- Avogadro constant = 6.02214076e23 mol⁻¹.
- Boltzmann constant = R/Avogadro constant.
- Internal number density = molar density × Avogadro constant × 10⁻³⁰,
  in inverse cubic angstrom.

The implementation uses Gross and Sadowski, Industrial & Engineering
Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887:
Table 1 and Appendix A, particularly A.3–A.19 and A.22–A.33.

`Ares_J_mol` is the residual Helmholtz energy relative to the ideal gas at
the same temperature, density, and composition. `Hres_J_mol` is residual
enthalpy.

There are two entropy reference conventions in the supplied material.
The public numerical table uses the same-temperature, same-density
ideal-gas reference: its values satisfy
Sres = (Hres - RT(Z-1) - Ares)/T.
Accordingly, the required `Sres_J_mol_K` field uses that convention.
The additional `Sres_PT_J_mol_K` field implements paper equation A.48,
using the ideal gas at the same temperature and pressure:

    Sres_PT = Sres + R*log(Z)

`Gres_J_mol` uses the same-temperature, same-pressure reference, so that

    Gres = Hres - T*Sres_PT = RT*sum(x .* lnphi)

No ideal-gas heat-capacity model, association term, or polar term is included.

## Numerical method

The residual Helmholtz energy is the hard-chain plus dispersion contribution.
Diameter and unlike-pair combining rules follow A.9, A.14, and A.15.
Density-independent moment ratios remove zero-density divisions in A.6;
`log1p` preserves dilute-limit accuracy. Pressure uses its analytic density
derivative.

Temperature and unconstrained composition derivatives use complex-step
differentiation of that same analytic Helmholtz expression. Composition is
not renormalized during internal differentiation. Thus the explicit derivative
of the chain prefactor is retained, including the contribution omitted from
the printed A.35. Differentiating the original contact function also avoids
transcribing derivative-equation typographical errors.

Density calculations locate spinodals and solve pressure on increasing
pressure branches with safeguarded Newton iterations. Searches include a
logarithmic dilute grid, a dense grid, and refinement of local minima of the
pressure slope. `"vapor"` selects the lowest mechanically stable root;
`"liquid"` selects the highest. `"stable"` selects the root with minimum
Gibbs energy at the requested composition. If only one root exists, all
three requests select it.

This homogeneous stability choice is not a mixture flash or a global
composition-stability analysis. Metastable liquid and vapor roots can be
requested explicitly.

Binary bubble calculations solve both component fugacity equalities in
log pressure and vapor-composition log ratio, with damping, multiple
parameter-derived guesses, and a successive-substitution fallback direction.
Liquid and vapor use the highest and lowest mechanically stable density
roots, respectively. Pure and endpoint compositions use a bracketed
saturation fugacity calculation. Numerically coalescing phases are rejected
rather than accepted as a trivial bubble solution.

Numerical searches are finite and cannot guarantee every root for all
possible extreme parameters. Close to criticality, at very small saturation
pressures, or in unusually complex phase diagrams, a bubble calculation may
return `converged=false`. That result does not prove absence of coexistence.
No global search for competing liquid-liquid equilibria is performed.

## Input and failure behavior

Vectors must have matching lengths of one or two. Mole fractions must be
finite, nonnegative, and sum to one within 1e-8; only that small normalization
roundoff is corrected. Zero mole fractions are supported. Segment counts,
diameters, and molar masses must be positive. Segment energy parameters may
be zero to permit a hard-chain limit.

The interaction matrix must be finite, symmetric, and have zero diagonal.
It is held constant with temperature. Temperature and requested pressure
must be positive. Fixed-density calculations also permit zero density.
Packing fractions at or above pi/(3*sqrt(2)) are rejected.

Invalid inputs raise ArgumentError or DomainError. An unresolved state or
bubble point returns NaN properties with `converged=false` and a message.
Nonfinite intermediate density-search derivatives raise a clear error.

Fixed-density evaluation can return negative pressure on an unstable
isotherm. Its convergence flag means that the EOS was evaluated successfully;
it does not certify mechanical or phase stability.

## Delivery and self-review

The frozen delivery contains the manifest, entry file, example, and tests.
No tools, compiler, or test execution were used during preparation, as
required by the tool-free envelope. Consequently, no runtime pass is claimed.

Reasoning-based review checked dimensional conversions, Table 1 signs and
indices, the zero-density limit, Helmholtz/pressure consistency, independent
composition differentiation, entropy reference conventions, Gibbs identities,
phase-root selection, and rejection of trivial bubble solutions.

The included tests cover all 20 supplied public states, pressure round trips,
zero-density behavior, independent density/temperature/particle-number
derivative checks, component permutation, invalid inputs, pure saturation,
and binary bubble fugacity equality. Public-reference tolerances accommodate
display rounding and reference implementation differences; derivative and
thermodynamic identity checks use tighter independent tolerances.
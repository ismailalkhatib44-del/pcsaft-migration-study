# PCSAFT

A self-contained Julia implementation of non-associating Gross–Sadowski
PC-SAFT for one or two components, with explicit component parameters.
The runtime dependency is Julia's LinearAlgebra standard library.

The manifest is `submission.toml`; the entry file is `src/PCSAFT.jl`,
defining module `PCSAFT`.

## Usage

Start Julia with `julia --project=.` and enter:

    using PCSAFT
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.5, 0.5]
    state = evaluate_state(298.15, 8e6, x, m, sigma, epsilon, mass, kij, "stable")
    pressure = evaluate_pressure(298.15, state.rho_mol_m3, x, m, sigma, epsilon, kij)

A binary bubble calculation:

    m = [2.0020, 3.0576]
    sigma = [3.6184, 3.7983]
    epsilon = [208.110, 236.770]
    mass = [44.0956, 86.1754]
    bubble = bubble_point(300.0, [0.4, 0.6], m, sigma, epsilon, mass, zeros(2, 2))

Check `converged` before using results. Invalid inputs throw argument,
dimension, or domain errors. Numerical failure returns `converged=false`
and an explanatory `message`.

## Units and reference states

Inputs use K, Pa, mol/m3, segment diameters in angstrom, energy parameters
epsilon/k in K, and molar masses in g/mol. Outputs use J/mol, J/(mol K),
mol/m3, and optional mass density `rho_kg_m3` in kg/m3.

Constants: R = 8.31446261815324 J/(mol K) and
N_A = 6.02214076e23 mol^-1. Internal molecular number density in
angstrom^-3 equals molar density times N_A times 1e-30.
The implied Boltzmann constant is R/N_A.

`Z` includes the ideal-gas contribution. `Ares_J_mol` uses an ideal gas
at the same temperature and density. `Sres_J_mol_K` uses that same
temperature-and-density reference, matching the supplied public table.
`Sres_TP_J_mol_K` separately returns entropy relative to an ideal gas at
the same temperature and pressure. `Hres_J_mol` and `Gres_J_mol` use the
temperature-and-pressure reference.

With a = Ares/(RT) and a_T evaluated at fixed density and composition:

- Z = 1 + rho (partial a / partial rho).
- Hres/(RT) = -T a_T + Z - 1.
- Sres_J_mol_K/R = -T a_T - a.
- Sres_TP_J_mol_K = Sres_J_mol_K + R log(Z).
- Gres = Hres - T Sres_TP = RT [a + Z - 1 - log(Z)].
- Gres/(RT) = sum(x .* lnphi).

`lnphi` contains natural logarithms of fugacity coefficients.
Component fugacity is x[i] * P * exp(lnphi[i]).

Compositions must be nonnegative and sum to one within 1e-8; rounding
within that tolerance is normalized. Parameters must be finite and
positive. The interaction matrix must be symmetric with zero diagonal.
Segment numbers below one are supported.

## Bounded repair

The disclosed discrepancies identify an entropy reference-state mismatch.
The prior artifact returned the temperature-and-pressure residual entropy
in `Sres_J_mol_K`. The public values instead correspond to the
temperature-and-density residual entropy: their difference is the
R log(Z) conversion in equation A.47 of the supplied paper.

The repair changes the required entropy field to -R(T a_T + a) and exposes
the previous temperature-and-pressure entropy as `Sres_TP_J_mol_K`.
The EOS, derivatives, density selection, fugacity, enthalpy, Gibbs energy,
and bubble solver retain their prior formulas. Tests and documentation
now distinguish the two entropy references. No case-dependent correction
or fitted entropy adjustment is used.

## Numerical methods

Appendix A supplies the hard-sphere, chain, and dispersion Helmholtz terms.
Pressure uses their analytic density derivative. Temperature and
unconstrained composition derivatives use complex-step differentiation
of the same Helmholtz expression, including temperature-dependent
diameters and the direct composition dependence of chain bonding.

Density searches locate spinodals on a combined logarithmic and linear
packing-fraction grid, then use safeguarded Newton iteration within stable
intervals. The domain ends just below pi/(3 sqrt(2)). Vapor and liquid
select the lowest and highest mechanically stable density roots. If only
one root exists, both select it. Stable selects the smallest homogeneous
molar Gibbs energy at the specified composition; it is not a mixture flash
or a tangent-plane stability analysis.

Bubble calculations solve pressure equality and both component chemical
potential equalities in logarithmic densities and a composition log ratio.
A deflated residual discourages identical-phase solutions. Multiple starts
are followed by checks on pressure, chemical potentials, mechanical
stability, and density branches. Pure endpoints use a separate saturation
bracket. A search without a distinct solution reports failure.

Finite scans do not guarantee finding every possible root. Extremely
narrow critical regions or pathological parameters can yield unsuccessful
results. Fixed-density evaluation may return negative pressure or an
unstable state because it evaluates the EOS directly.

## Migration decisions

The model follows Gross and Sadowski, Industrial & Engineering Chemistry
Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887, and the supplied
Fortran implementation. Full-precision dispersion constants come from
PERTPAR. C1 includes the reciprocal correction identified in the Fortran
comments.

The migration removes COMMON blocks, fixed component storage, file-driven
inputs, the malformed standalone TEST call, and uninitialized caloric
outputs. Properties are calculated at the final density. The composition
derivative includes the direct derivative of x[i](1-m[i]) log(g[i,i]),
present in the Fortran but omitted from printed equation A.35.

## Self-checks and validation status

Run the included checks with:

    julia --project=. -e 'using Pkg; Pkg.test()'

Tests cover invalid inputs, the zero-density limit, all 20 public density,
Helmholtz, enthalpy, and entropy rows, pressure inversion, finite differences
of Helmholtz energy, both entropy reference states, Gibbs and fugacity
identities, component permutation, binary bubble equilibrium, and pure
endpoint saturation.

The repair was reviewed algebraically against equations A.47–A.50 and
the disclosed entropy discrepancies. Under the tool-free delivery envelope,
no compilation or tests were run on this repaired artifact.
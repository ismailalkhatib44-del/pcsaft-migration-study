# PC-SAFT for Julia

Self-contained non-associating PC-SAFT for one or two components, based on
Gross and Sadowski, *Industrial & Engineering Chemistry Research* 40
(2001), 1244–1260, Table 1 and Appendix A. Only Julia standard libraries
are required. Julia 1.9 or later is supported.

The discovery manifest is `submission.toml`; the entry file is
`src/PCSAFT.jl`, defining module `PCSAFT`.

## Usage

Start Julia with `julia --project=.` and use:

```julia
using PCSAFT

m = [1.0000, 2.0020]
sigma = [3.7039, 3.6184]
epsilon = [150.030, 208.110]
mass = [16.0425, 44.0956]
kij = [0.0 0.0; 0.0 0.0]
x = [0.5, 0.5]

s = evaluate_state(423.15, 2e6, x, m, sigma, epsilon, mass, kij, "stable")
@assert s.converged
println(s.rho_mol_m3, " ", s.Z, " ", s.lnphi)

p = evaluate_pressure(423.15, s.rho_mol_m3, x, m, sigma, epsilon, kij)

bubble = bubble_point(
    300.0, [0.5, 0.5],
    [2.0020, 3.0576], [3.6184, 3.7983], [208.110, 236.770],
    [44.0956, 86.1754], zeros(2, 2))
println(bubble)
```

Alternatively, `include("src/PCSAFT.jl"); using .PCSAFT` loads the module
directly without package installation.

All parameter vectors use the same component order. Mole fractions must
be nonnegative and sum to one within `1e-8`; rounding within that tolerance
is normalized. Parameters must be finite and positive. The interaction
matrix must be symmetric with zero diagonal.

## Units and departure conventions

Temperature is K, pressure Pa, density mol/m³, energies J/mol, and entropy
J/(mol K). The explicitly named inputs `sigma_A` and `molar_mass_g_mol`
use angstrom and g/mol. `epsilon_K` is epsilon divided by Boltzmann's
constant. Segment number is dimensionless.

Constants are `R = 8.31446261815324 J/(mol K)` and
`N_A = 6.02214076e23 mol^-1`. One cubic metre contains `1e30` cubic
angstrom. Number density is converted from molar density using these
constants. Molar mass affects only reported mass density.

Writing `alpha = Ares/(R*T)` and taking its temperature derivative at
fixed molar density and composition:

- `Z = 1 + rho*alpha_rho`, including the ideal contribution.
- `Ares_J_mol = R*T*alpha`, relative to the ideal gas at the same T and density.
- `Hres_J_mol = R*T*(-T*alpha_T + Z - 1)`.
- `Sres_J_mol_K = R*(-alpha - T*alpha_T)`, the entropy departure at the
  same T and density. This matches the supplied public reference values.
- `Sres_TP_J_mol_K = Sres_J_mol_K + R*log(Z)`, the entropy departure at
  the same T and pressure, corresponding to paper Eq. A.48.
- `Gres_J_mol = R*T*(alpha + Z - 1 - log(Z))`.
- `lnphi` contains natural logarithms of component fugacity coefficients.

The distinction between the two entropy departures is intentional:
the public table's entropy column follows the fixed-density convention.
The returned `Z` is the full compressibility factor, whereas the public
source's displayed field is `Z-1`.

## Equations and numerical methods

The Helmholtz energy implements hard spheres, chain formation, and the
two dispersion terms. It uses temperature-dependent diameters,
Lorentz–Berthelot combining rules, and the supplied seven-term universal
coefficient series. There are no association or polar contributions.

A small internal second-order automatic differentiation type supplies
density, temperature, and independent composition derivatives.
All thermodynamic quantities derive from the same Helmholtz expression.
This includes the explicit composition derivative of the chain prefactor
in A.4, which is missing from the printed A.35 expression. The mislabeled
left side of A.38 is interpreted as the dispersion contribution.

The hard-sphere Helmholtz expression is algebraically rearranged to avoid
division by density. `log1p` preserves its dilute limit, and an exact
zero-density pressure evaluation returns `Z=1` and `Ares=0`.

Density solving brackets pressure roots between numerically located
spinodals. Only roots with positive pressure slope are selected:

- `"vapor"` selects the lowest-density root.
- `"liquid"` selects the highest-density root.
- `"stable"` selects the root with the smallest homogeneous Gibbs energy.

When only one mechanically stable root exists, all three selectors
return that root. `"stable"` compares homogeneous roots at the specified
composition; it does not perform a mixture phase-stability or flash analysis.

The binary bubble solver uses damped Newton iteration and deterministic
multistarts for pressure equality and both chemical-potential equalities.
Its Newton Jacobian uses central finite differences of the coexistence
residuals; thermodynamic derivatives themselves use automatic
differentiation. Final checks require positive pressure, positive
pressure slopes, separated densities, and the outer vapor/liquid
density branches. Exact composition endpoints use pure saturation.

Invalid inputs raise descriptive errors. Unsuccessful state and bubble
searches return `converged=false` and a message. Check that flag before
using values. A successful fixed-density evaluation can still represent
negative pressure or mechanical instability; its separate
`mechanically_stable` field identifies the latter.

Spinodal detection and bubble multistarts have finite resolution.
Extremely close to criticality, very small saturation pressures, or
unusual parameters can cause a reported failure. Bubble calculations
do not establish global stability against additional liquid phases.

## Validation

Run the included tests with:

```text
julia --project=. test/runtests.jl
```

The tests cover all 20 supplied public states, pressure inversion,
zero-density limits, component permutation, absent-component limits,
thermodynamic identities, independent finite-difference derivatives,
binary bubble closure, pure saturation endpoints, and input rejection.
Rounded public values are used only in tests, never in calculations.

This submission was produced under the tool-free envelope. No compilation
or numerical tests were executed. The performed self-review was
reasoning-based: coefficient transcription, SI conversions, derivative
rules, composition differentiation, entropy conventions, branch selection,
and convergence/failure paths were checked against the supplied material.
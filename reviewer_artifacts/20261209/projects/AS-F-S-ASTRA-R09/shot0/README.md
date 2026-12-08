# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT equation of state for one or two explicitly parameterized components.
Only the Julia standard library is required.

The interoperability manifest is `submission.toml`; its entry file is
`src/PCSAFT.jl`, defining module `PCSAFT`.

## Usage

From this directory, start Julia with `julia --project=.`:

```julia
using PCSAFT

T = 298.15
P = 8.0e6
x = [0.5, 0.5]
m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.030]
mass = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

s = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
@assert s.converged
println(s.rho_mol_m3, " ", s.Z, " ", s.lnphi)

p = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, kij)
```

Binary bubble-point example:

```julia
b = bubble_point(
    300.0, [0.5, 0.5],
    [2.0020, 3.0576], [3.6184, 3.7983], [208.110, 236.770],
    [44.0956, 86.1754], zeros(2, 2))
if b.converged
    println(b.P_Pa, " ", b.y_vapor)
else
    println(b.message)
end
```

Alternatively, include `src/PCSAFT.jl` and use `.PCSAFT`; package installation
and external data are unnecessary.

## Units and reference conventions

External temperature, pressure, and molar density are K, Pa, and mol/m³.
`sigma_A` is in angstrom, `epsilon_K` is epsilon divided by Boltzmann's
constant in K, and input molar mass is g/mol. Mass density is returned in
kg/m³. Energies are J/mol and entropies J/(mol K).

Constants are `R = 8.31446261815324 J/(mol K)` and
`N_A = 6.02214076e23 mol⁻¹`. Internally,
number density in angstrom⁻³ equals molar density times `N_A * 1e-30`.
Molar mass affects only conversion to mass density.

`Z` includes the ideal-gas contribution: an ideal gas has `Z = 1`.

The public reference table's entropy numbers use the ideal gas at the same
temperature and density. Accordingly:

- `Ares_J_mol = R*T*a`, where `a = Ares/(n*R*T)`.
- `Ures_J_mol = -R*T²*(∂a/∂T)_rho,x`.
- `Hres_J_mol = Ures + R*T*(Z-1)`.
- `Sres_J_mol_K = (Ures-Ares)/T`, matching that public table.
- `Sres_TP_J_mol_K = Sres_J_mol_K + R*log(Z)` is the same-pressure
  convention in paper equations A.47–A.48.
- `Gres_J_mol = Hres - T*Sres_TP` and
  `lnphi` uses the same-temperature, same-pressure ideal-gas reference.

Providing both entropy conventions makes the reference distinction explicit.

## Equations and numerics

The implementation uses Gross and Sadowski, *Industrial & Engineering
Chemistry Research* 40 (2001), 1244–1260, supplied Table 1 and Appendix A:

- Temperature-dependent segment diameters, hard-sphere moments, hard-chain
  Helmholtz energy, and both dispersion contributions.
- Arithmetic diameter and geometric energy combining rules, with symmetric,
  temperature-independent `kij`.
- Exact forward differentiation of the implemented Helmholtz expression
  for density, temperature, and unconstrained composition derivatives.
- Chemical potentials from A.33, including differentiation of the explicit
  chain-composition prefactor. This also includes the direct
  `-(m_k-1)*log(g_kk)` term absent from the printed A.35.
- A density-independent-moment form of A.6 and `log1p` evaluations that
  retain the zero-density limit.

Density inversion locates spinodals and solves on mechanically stable
pressure intervals using safeguarded Newton iteration. `"vapor"` selects
the lowest-density root; `"liquid"` selects the highest-density root.
With only one stable root these selections coincide. `"stable"` minimizes
Gibbs energy among homogeneous roots at the specified composition; it does
not perform a global mixture phase-stability analysis or flash calculation.

Bubble calculations solve pressure equality and both chemical-potential
equalities with multiple initial estimates and a safeguarded Newton method.
A finite-difference Jacobian is used only for this nonlinear solver.
Returned success additionally requires positive pressure, mechanical
stability, distinct densities, the requested density branches, and fugacity
closure. Pure endpoints reduce to an EOS saturation calculation.

Inputs are validated without modifying caller-owned arrays. Compositions
must be nonnegative and sum to one within `1e-8`; accepted roundoff is
normalized. Invalid input raises an informative error. Unresolved state or
bubble calculations return `converged=false`, a message, and NaN properties.

No association, explicit polar terms, temperature-dependent interactions,
solid equilibrium, global liquid-liquid stability search, or critical-point
solver is included. Finite spinodal resolution and ill-conditioned
coexistence can limit calculations very close to criticality. Bubble
solutions with density ratios below 1.001 are deliberately not reported as
resolved two-phase results. Extremely small liquid pressures can also reach
Float64 cancellation limits. Always inspect `converged`.

## Verification

Run the supplied checks with:

```text
julia --project=. test/runtests.jl
```

They cover the 20 supplied rounded public states, pressure inversion,
independent finite-difference thermodynamic identities, Gibbs/fugacity
consistency, component permutation, the vacuum limit, input rejection,
pure saturation, and binary vapor-liquid closure.

This submission was prepared without execution tools. Reasoning-based
self-review checked coefficient transcription, unit conversions, derivative
rules, entropy references, chain-composition differentiation, and solver
acceptance criteria. Compilation and numerical test execution have not been
performed; the included checks are executable verification, not claimed
passing results.
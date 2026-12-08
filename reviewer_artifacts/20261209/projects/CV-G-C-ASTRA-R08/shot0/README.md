# GrossPCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for pure fluids
and binary mixtures with explicit parameters. Julia 1.9 or later is required.
Only the LinearAlgebra standard library is used at runtime.

The interoperability manifest is `submission.toml`; its entry file is
`src/GrossPCSAFT.jl`, defining module `GrossPCSAFT`.

## Usage

Start Julia with `julia --project=.` from this directory:

```julia
using GrossPCSAFT

# Explicit methane/propane parameters; component order is preserved.
m       = [1.0000, 2.0020]
sigma   = [3.7039, 3.6184]       # angstrom
epsilon = [150.030, 208.110]     # epsilon/k, K
mass    = [16.0425, 44.0956]     # g/mol
kij     = [0.0 0.0; 0.0 0.0]
x       = [0.4, 0.6]

s = evaluate_state(300.0, 2e6, x, m, sigma, epsilon, mass, kij, "stable")
if s.converged
    println(s.rho_mol_m3)
    println(s.lnphi)
    println(s.Hres_J_mol)
end

p = evaluate_pressure(300.0, 800.0, x, m, sigma, epsilon, kij)

b = bubble_point(200.0, x, m, sigma, epsilon, mass, kij)
if b.converged
    println((b.P_Pa, b.y_vapor))
end
```

The runner can alternatively `include("src/GrossPCSAFT.jl")` and access the
functions through the resulting module, without package installation.

## Units and conventions

Inputs use K, Pa, mol/m3, dimensionless mole fractions and segment numbers.
Segment diameter is in angstrom, energy parameter epsilon/k in K, and the
specified molar-mass argument in g/mol. Returned mass density is kg/m3.
Energies are J/mol and entropies J/(mol K).

Constants are R = 8.31446261815324 J/(mol K) and
Avogadro's constant = 6.02214076e23 mol^-1. Internally, molecular number
density in angstrom^-3 equals molar density times Avogadro's constant
times 1e-30. The corresponding Boltzmann constant is R/Avogadro's constant.

`Z` is the complete compressibility factor, not Z minus one.
`Ares_J_mol` is RT times the reduced residual Helmholtz energy at T and density.
`lnphi` contains natural logarithms of fugacity coefficients; fugacities
are x[i] * exp(lnphi[i]) * P.

The supplied public entropy observations use the ideal gas at the same
temperature and density as reference. Accordingly, `Sres_J_mol_K` and its
explicit alias `Sres_TV_J_mol_K` return

    Sres_TV/R = -T * (partial alpha/partial T at fixed density,x) - alpha.

The paper's pressure-reference entropy is also returned:

    Sres_TP = Sres_TV + R*log(Z).

Use `Sres_TP_J_mol_K` with `Hres_J_mol` and `Gres_J_mol` in the identity
Gres = Hres - T*Sres_TP. This distinction matters: the public entropy
column does not satisfy that identity when interpreted as pressure-reference
entropy. Both conventions are exposed rather than conflated.

## Numerical behavior

A single Helmholtz formulation implements Appendix A.3–A.19. Local
second-order forward differentiation supplies density derivatives; first
derivatives of the same expression provide composition and temperature
properties. Temperature differentiation holds molecular density fixed.
Independent composition differentiation includes the explicit chain term.

The hard-sphere formula is rearranged into moment ratios, and contact
functions use `log1p`, giving a regular zero-density limit. No density
finite differences enter pressure or homogeneous properties.

Density inversion partitions the physical packing-fraction interval at
stationary pressures and uses safeguarded Newton iteration on increasing
branches. `"vapor"` selects the lowest stable density root and `"liquid"`
the highest. With one available root, both select it. `"stable"` selects the
lowest Gibbs energy among mechanically stable roots at the given composition;
it does not perform a composition-changing global phase-stability analysis.

Pure saturation brackets chemical-potential equality in pressure. Binary
bubble calculations solve pressure and both chemical-potential equalities
using damped Newton iterations and several parameter-based starting states.
The Newton Jacobian uses central numerical differences of those residuals.
Final solutions are independently checked against the outer density branches,
mechanical stability, distinct densities, and chemical-potential equality.

Inputs are validated for dimensions, finiteness, positivity, normalized
composition, and symmetric zero-diagonal kij. Composition sums within 1e-8
of one are normalized for rounding. Zero mole fractions are supported.
Fixed-density pressure accepts zero density and can return negative pressure
or negative compressibility slope for an imposed homogeneous state.

Missing roots or unsuccessful coexistence searches return `converged=false`;
invalid inputs raise clear errors. Bubble calculation has bounded iteration
counts. Very near criticality, extreme parameters, or complicated phase
topologies can prevent convergence. This is a vapor-liquid solver, not a
general flash or liquid-liquid equilibrium implementation. No association,
polar, or ideal-gas heat-capacity model is included.

## Scientific provenance and migration choices

Equations and coefficients come from the supplied Gross Fortran routines and
Gross and Sadowski, *Industrial & Engineering Chemistry Research* 40 (2001),
1244–1260, DOI 10.1021/ie0003887.

The implementation retains the full-precision dispersion coefficients from
PERTPAR, temperature-dependent segment diameters, and Lorentz–Berthelot
mixing with the supplied kij matrix. It explicitly includes the inverse
missing from the printed right side of A.11, as identified in the Fortran
documentation. Differentiating the Helmholtz expression also includes the
explicit chain-composition derivative absent from printed A.35.

The legacy COMMON blocks, fixed component limits, uninitialized caloric
outputs, ambiguous density variables, and unrestricted density Newton steps
are replaced by local state and checked numerical operations. Physical
constants follow the submission contract rather than the legacy rounded
constants. No compound-name database, public-case identification, or
reference-value interpolation is used by the implementation.

## Checks and delivery status

Run:

```text
julia --project=. -e "using Pkg; Pkg.test()"
```

The included tests cover all 20 supplied public observations, the ideal-gas
limit, zero density, component permutation, zero-composition endpoints,
pressure and temperature derivative identities, chemical potentials obtained
by perturbing mole numbers, pure coexistence, binary bubble fugacity
equality, and input validation. Public comparison tolerances account for
rounded displayed observations.

A reasoning-based self-review checked equation factors, coefficient indexing,
density conversion, derivative constraints, entropy references, root
selection, coexistence residuals, and Julia module organization. No tools,
compiler, or tests were executed in this frozen tool-free attempt; the tests
are provided for the runner and are not claimed to have passed.
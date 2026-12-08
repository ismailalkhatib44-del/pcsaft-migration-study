# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT equation for one or two components. Only Julia standard libraries are
used. Parameters are supplied explicitly; no compound database, reference-state
lookup, association term, or polar term enters the implementation.

The discovery manifest is `submission.toml`; the entry file is
`src/PCSAFT.jl`, defining module `PCSAFT`.

## Usage

From this directory, start `julia --project=.` and run:

```julia
using PCSAFT

m = [2.0020, 3.0576]
sigma = [3.6184, 3.7983]       # angstrom
epsilon = [208.110, 236.770]   # epsilon/k, K
mass = [44.0956, 86.1754]      # g/mol
kij = zeros(2, 2)
x = [0.4, 0.6]

s = evaluate_state(300.0, 1.0e6, x, m, sigma, epsilon, mass, kij, "liquid")
if s.converged
    println(s.rho_mol_m3)
    println(s.lnphi)
    p = evaluate_pressure(300.0, s.rho_mol_m3, x, m, sigma, epsilon, kij)
    println(p.P_Pa)
end

b = bubble_point(300.0, x, m, sigma, epsilon, mass, kij)
println(b)
```

Alternatively, `include("src/PCSAFT.jl"); using .PCSAFT` loads the module
directly. No dependency installation is needed.

## Units and conventions

Inputs use K, Pa, mol/m³, and the explicitly specified parameter units:
`sigma_A` in angstrom, `epsilon_K = epsilon/k` in K, and molar mass in g/mol.
Outputs use mol/m³, kg/m³, J/mol, and J/(mol K).
`Z` is the full compressibility factor, including the ideal contribution of one.
`lnphi` contains natural logarithms of fugacity coefficients.

Constants are `R = 8.31446261815324 J/(mol K)` and
`N_A = 6.02214076e23 mol⁻¹`. Thus `k_B = R/N_A`; one cubic angstrom is
`1e-30 m³`. Molar mass affects only the reported mass density.

Let `a = Ares/(RT)` and let `a_T` denote its derivative at fixed molar density
and composition. The outputs are:

- `Ares_J_mol = RT a`.
- `Hres_J_mol = RT[-T a_T + Z - 1]`.
- `Sres_J_mol_K = -R[a + T a_T]`.
- `Sres_TP_J_mol_K = Sres_J_mol_K + R log(Z)`.
- `Gres_J_mol = RT[a + Z - 1 - log(Z)]`.

The required entropy output follows the supplied public reference table,
whose numbers correspond to residual entropy relative to an ideal gas at the
same temperature and density. This is inferred from the table's numerical
thermodynamic identities. The additional `Sres_TP_J_mol_K` uses the same
temperature and pressure reference described in Appendix A.47–A.48.
Consequently, `Hres - T*Sres_TP = Gres`.

Compositions must be nonnegative and sum to one within `1e-8`; only rounding
within that tolerance is normalized. Component parameters and molar masses
must be finite and positive. `kij` must be finite, symmetric, and have zero
diagonal. Inputs are copied and never modified. Zero mole fractions are
supported, including infinite-dilution fugacity coefficients in homogeneous
states and pure endpoints in binary bubble calculations.

## Equations and numerical methods

The implementation uses Gross and Sadowski, *Industrial & Engineering
Chemistry Research* **40** (2001), 1244–1260, DOI 10.1021/ie0003887:
Table 1 and Appendix A.3–A.19 define the residual Helmholtz energy.
Lorentz–Berthelot mixing includes the supplied symmetric binary interaction
parameters.

The hard-sphere Helmholtz expression is algebraically rearranged using
density-independent moment ratios. This removes apparent divisions by zero
at zero density. Contact logarithms use `log1p`. Pressure uses the analytic
density derivative, including the derivative of the second-order
compressibility correction.

A small internal forward-differentiation type calculates temperature and
independent composition derivatives of the Helmholtz expression. Composition
is not renormalized during differentiation. This includes the explicit
derivative of the chain sum, `-(m_k-1)log(g_kk)`, omitted from the printed
A.35, and all temperature dependence of the segment diameters. Chemical
potentials follow A.33, and `lnphi = mu_res/(RT) - log(Z)`.

Density inversion partitions the interval below close packing using zeros of
`dP/drho`. Sampled derivative extrema are refined to resolve narrow loops;
pressure roots are then bracketed on mechanically stable intervals.

- `"vapor"` selects the lowest-density mechanical root.
- `"liquid"` selects the highest-density mechanical root.
- `"stable"` selects the minimum homogeneous molar Gibbs energy among roots
  at the supplied composition.
- If only one root exists, all three selections return it.

The stable selector does not perform a mixture phase-stability analysis or
a flash calculation. A homogeneous root may be unstable to separation into
phases of different composition.

Binary bubble calculations solve pressure equality and both chemical-potential
equalities using damped multistart Newton iteration in logarithmic packing
fractions and vapor-composition odds. Pure saturation and dense-phase chemical
potentials provide parameter-based initial estimates. Final checks require
distinct phases, positive mechanical slopes, pressure and fugacity closure,
and the outer liquid and vapor density roots.

The bubble solver returns a verified coexistence solution when found. It does
not enumerate all possible retrograde or multiple coexistence solutions, or
prove global stability against liquid–liquid separation. Near critical points,
extreme parameter asymmetry, and extremely small saturation pressures can
prevent convergence.

Invalid inputs raise clear errors. Unsuccessful state or bubble calculations
return `converged=false` and a message. Fixed-density evaluation accepts zero
density and can return negative pressure for a prescribed homogeneous state;
successful evaluation alone does not imply stability. Packing fractions at
or above `pi/(3sqrt(2))` are rejected.

## Validation and delivery note

Run the included tests with:

```text
julia --project=. test/runtests.jl
```

Tests cover all 20 supplied public states, pressure reconstruction,
Helmholtz derivatives, fugacity/Gibbs consistency, both entropy reference
conventions, component permutation, the vacuum limit, bubble equilibrium,
pure saturation endpoints, and invalid inputs. Reference-table tolerances
allow for displayed rounding and physical-constant differences.

This submission was prepared under the frozen tool-free envelope. No compiler,
Julia execution, or numerical test run was available. A reasoning-based
self-review checked coefficient transcription, density conversions,
Helmholtz/pressure differentiation, composition derivatives, entropy
conventions, phase-root selection, input validation, and failure reporting.
The test suite is supplied for execution by the runner; passing results are
not claimed.
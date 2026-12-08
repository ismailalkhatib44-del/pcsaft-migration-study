# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT equation for pure fluids and binary mixtures. Runtime calculations
use explicit parameters and Base Julia only. Julia 1.9 or later is required.

The evaluator manifest is `submission.toml`; its entry file is
`src/PCSAFT.jl`, defining module `PCSAFT`.

## Usage

From the project directory, start `julia --project=.` and enter:

```julia
using PCSAFT

m = [1.2414, 1.0000]
sigma = [3.2992, 3.7039]       # angstrom
epsilon = [89.223, 150.030]   # epsilon/k, K
mass = [28.0134, 16.0425]     # g/mol
kij = [0.0 0.03; 0.03 0.0]
x = [0.4, 0.6]

s = evaluate_state(300.0, 5e6, x, m, sigma, epsilon, mass, kij, "stable")
s.converged
s.rho_mol_m3
exp.(s.lnphi)

p = evaluate_pressure(300.0, 1000.0, x, m, sigma, epsilon, kij)

b = bubble_point(110.0, [0.2, 0.8], m, sigma, epsilon, mass, kij)
b.converged
b.P_Pa
b.y_vapor
```

A pure-fluid call uses length-one vectors and a `zeros(1,1)` interaction
matrix. The bubble interface requires two components and also supports
pure endpoints `[1,0]` and `[0,1]`.

All state quantities use K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K).
The parameter inputs retain the contract's explicit units: `sigma_A` in
angstrom, `epsilon_K` in kelvin, and `molar_mass_g_mol` in g/mol.
Segment numbers are dimensionless. Composition must be finite,
nonnegative, and sum to one within 1e-8; accepted rounding error is
normalized. Parameters are copied, so calls do not modify input arrays.

## Returned quantities and conventions

All functions return named tuples.

- `evaluate_pressure`: `P_Pa`, total `Z`, `Ares_J_mol`, and `converged`.
  It also returns packing fraction, the SI derivative `dP_drho`, and
  `mechanically_stable`. Zero density gives the exact ideal-gas limit.
- `evaluate_state`: `rho_mol_m3`, `rho_kg_m3`, total `Z`, `Ares_J_mol`,
  `Hres_J_mol`, `Sres_J_mol_K`, `lnphi`, and `converged`, with additional
  Gibbs energy, entropy convention, and pressure-residual diagnostics.
- `bubble_point`: `P_Pa`, normalized `y_vapor`,
  `rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`, with component
  log-fugacity and pressure residuals.

The public reference's entropy values correspond to residual entropy
relative to an ideal gas at the same temperature and density. Accordingly,
`Sres_J_mol_K` uses that convention. The paper also defines residual entropy
relative to an ideal gas at the same temperature and pressure; this is
returned separately as `Sres_TP_J_mol_K`.

Writing `a = Ares/(RT)` and taking `a_T` at fixed molar density and
composition:

```text
Z          = 1 + rho * a_rho
Hres       = RT * (-T*a_T + Z - 1)
Sres       = R * (-T*a_T - a)
Sres_TP    = Sres + R*log(Z)
Gres       = RT * (a + Z - 1 - log(Z))
Gres       = Hres - T*Sres_TP
Gres/(RT)  = sum(x .* lnphi)
```

`Z` includes the ideal-gas contribution. The supplied public website
displayed `Z-1` in its compressibility field.

Constants are `R = 8.31446261815324 J/(mol K)`,
`N_A = 6.02214076e23 mol^-1`, `k_B = R/N_A`, and
`1 angstrom^3 = 1e-30 m^3`.

## Scientific and numerical implementation

The implementation follows Gross and Sadowski, *Industrial & Engineering
Chemistry Research* **40** (2001), 1244–1260,
doi:10.1021/ie0003887, particularly Appendix A. Dispersion coefficients
retain the supplied Fortran source's precision.

A single residual Helmholtz expression supplies density, temperature,
and composition derivatives through an internal second-order forward
differentiation scalar. This preserves the explicit composition derivative
of the chain term and all temperature dependence of segment diameter.
The reciprocal correction to Eq. A.11 is included. Density factors in the
hard-sphere expression are cancelled analytically, and `log1p` is used to
retain dilute-limit accuracy.

The legacy COMMON blocks, fixed component storage, interactive driver,
uninitialized caloric return path, and unchecked density iteration are
replaced with independent functions and explicit results.

Density solving partitions an isotherm at numerically located stationary
points, then uses bracketed Newton iterations. Roots with negative
mechanical slope are excluded. `"vapor"` selects the lowest-density root,
`"liquid"` the highest-density root, and `"stable"` the minimum homogeneous
Gibbs-energy root at the requested composition. If only one acceptable
root exists, either phase request selects it. `"stable"` does not perform
a mixture flash or a global composition-stability analysis.

Bubble solving uses log pressure and a normalized binary composition
coordinate, phase-specific density roots, damped Newton steps, and a
fugacity-ratio fallback. Initial estimates are calculated from the supplied
parameters. No reference-state lookup is used. A final solution must satisfy
both component fugacity equalities with separated, positive phase densities.

Iterations and initial-start searches are bounded. Numerical failure returns
`converged=false`; invalid inputs raise descriptive errors. Packing fractions
are restricted below the close-packing bound `pi/(3sqrt(2))`. Extremely narrow
spinodal intervals may escape the finite stationary-point scan. Bubble states
with less than 0.1% relative density separation are rejected to avoid reporting
a collapsed homogeneous solution near criticality. Association, polar terms,
global phase stability, and general multiphase flash calculations are outside
this implementation.

## Validation and finalization note

Run the supplied checks with:

```text
julia --project=. test/runtests.jl
```

The tests contain all 20 disclosed density/caloric reference states, all six
fugacity references, all nine bubble references, thermodynamic derivative
identities, component-order invariance, zero-density behavior, and invalid-input
checks. Reference values are confined to the test file.

This submission received a reasoning-based self-review of equations,
coefficient ordering, SI conversions, derivative conventions, root selection,
bubble residuals, input validation, and Julia interfaces. No tools, compiler,
or tests were executed in the frozen tool-free attempt; the included tests
are executable checks, not a claim of observed passing results.
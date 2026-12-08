# PCSAFT

A self-contained Julia implementation of the non-associating Gross–Sadowski
2001 PC-SAFT model for one or two components. The implementation accepts
explicit parameters and uses no compound database or external dependencies.
Association and polar contributions are outside the model.

The discovery manifest is `submission.toml`; its entry file is
`src/PCSAFT.jl`, defining module `PCSAFT`.

## Usage

Start Julia with `julia --project=.` in the project directory.

```julia
using PCSAFT

x = [0.5, 0.5]
m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.030]
mass = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

state = evaluate_state(298.15, 2e6, x, m, sigma, epsilon, mass, kij, "stable")
@assert state.converged
state.rho_mol_m3, state.Z, state.phi
state.Ares_J_mol, state.Hres_J_mol, state.Sres_J_mol_K

pressure = evaluate_pressure(298.15, state.rho_mol_m3,
                             x, m, sigma, epsilon, kij)

bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)
@assert bubble.converged
bubble.P_Pa, bubble.y_vapor
bubble.rho_liquid_mol_m3, bubble.rho_vapor_mol_m3
```

For a pure component, supply length-one vectors and `zeros(1,1)` for `kij`.
All returned results are named tuples.

## Units and conventions

- Temperature: K; pressure: Pa; molar density: mol/m3.
- `sigma_A`: angstrom; `epsilon_K`: epsilon/k in K; segment number: dimensionless.
- Input molar mass: g/mol; returned mass density: kg/m3.
- Residual Helmholtz energy and enthalpy: J/mol; residual entropy: J/(mol K).
- `Z` is the full compressibility factor, including the ideal contribution.
- `R = 8.31446261815324 J/(mol K)` and
  `N_A = 6.02214076e23 mol^-1`. Internally, molecular number density in
  angstrom^-3 is `rho_mol_m3 * N_A * 1e-30`.
- Unlike diameters use the arithmetic mean; unlike energies use
  `sqrt(epsilon_i * epsilon_j) * (1 - kij)`.
- Compositions must be nonnegative and sum to one within `1e-8`; accepted
  roundoff is normalized. Parameter vectors must share component order.
  `kij` must be finite, symmetric, and have a zero diagonal.

Writing `a = Ares/(nRT)`, the implementation uses

```text
Z       = 1 + rho * da/drho
Hres    = RT * (-T * da/dT + Z - 1)
Sres    = R * (-T * da/dT - a)
Sres_TP = Sres + R * log(Z)
```

Temperature derivatives hold molecular density and composition fixed.
`Sres_J_mol_K` is the fixed-density residual entropy, matching the supplied
public reference table. The additional `Sres_TP_J_mol_K` is the residual
entropy relative to an ideal gas at the same temperature and pressure.

Fugacity coefficients use the independent mole-fraction derivatives of the
complete Helmholtz expression, followed by the chemical-potential projection
in equation A.33. Both `lnphi` and `phi` are returned. Gibbs energy
`Gres_J_mol` uses the temperature-and-pressure residual convention.

## Phase calculations and failures

Density roots are bracketed in packing fraction, with logarithmic sampling
for dilute vapor and refinement of sampled isotherm extrema. Mechanically
unstable roots are discarded. `"vapor"` selects the smallest remaining
density; `"liquid"` selects the largest; `"stable"` selects the minimum
homogeneous Gibbs energy among roots at the specified composition. A single
remaining root is valid for any of these selections.

This definition of `"stable"` compares homogeneous roots at fixed
composition; it does not perform a mixture flash or a global composition
stability analysis.

Bubble calculations enforce equal pressure and equal component fugacities,
using logarithmic pressure, a vapor-composition logit, damped Newton steps,
and restarts based on EOS dimensional scales. Endpoint liquid compositions
use pure-component saturation. Accepted bubble solutions have distinct
positive phase densities and maximum logarithmic fugacity residual below
`2e-8`.

The search is restricted to packing fractions below `0.74048`. Density roots
must meet pressure tolerance `1e-6 * P + 1e-4 Pa`. Calculations without an
acceptable root or bubble solution return `converged=false`, a reason, and
NaN thermodynamic outputs. Invalid input raises an error. Check `converged`
before using a result. Fixed-density pressure evaluation also supports the
zero-density limit and can describe states with negative EOS pressure.

## Scientific basis and checks

The Helmholtz and pressure expressions follow Gross and Sadowski,
*Industrial & Engineering Chemistry Research* **40** (2001), 1244–1260:
Table 1 and Appendix A. Temperature and composition derivatives are
computed by a small internal forward-differentiation implementation.
Pressure uses the analytical Appendix A expressions.

Run the included checks with:

```julia
using Pkg
Pkg.test()
```

The tests cover all 20 supplied homogeneous reference states, all six
fugacity examples, all nine bubble examples, component permutation,
thermodynamic derivative identities, vacuum behavior, and input rejection.
Reference values occur only in the test file.

Final self-review was reasoning-based: SI conversion, the pure hard-sphere
Carnahan–Starling limit, dilute limits, analytical pressure differentiation,
temperature derivative signs, chemical-potential projection, entropy
conventions, and rejection of trivial bubble solutions were reviewed.
Compilation and tests were not executed in the frozen tool-free attempt.
# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski
2001 PC-SAFT equation for one or two components. Only Julia standard
libraries are used. All calculations use explicit component parameters;
there is no production component database or reference-case lookup.

The evaluator interface is declared in `submission.toml`; the entry file
is `src/PCSAFT.jl`, defining module `PCSAFT`.

## Usage

Start Julia with `julia --project=.` and evaluate:

    using PCSAFT

    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    masses = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.5, 0.5]

    state = evaluate_state(
        298.15, 2.0e6, x, m, sigma, epsilon, masses, kij, "stable"
    )
    fugacity_coefficients = exp.(state.lnphi)

    fixed = evaluate_pressure(
        298.15, state.rho_mol_m3, x, m, sigma, epsilon, kij
    )

    bubble = bubble_point(
        110.0, x, m, sigma, epsilon, masses, kij
    )

The entry file can also be loaded directly:

    include("src/PCSAFT.jl")
    using .PCSAFT

For a pure fluid, supply length-one vectors and `zeros(1,1)` for `kij`.

Inputs use K, Pa, mol/m³, segment diameter in angstrom, epsilon/k in K,
and molar mass in g/mol. Compositions must be nonnegative and sum to one
within 1e-8; accepted rounding differences are normalized. Parameter
vectors must have matching lengths. Interaction matrices must be finite,
symmetric, and have zero diagonal.

Outputs use mol/m³, kg/m³, J/mol, and J/(mol K). `Z` includes the ideal
contribution. `lnphi` contains natural logarithms of fugacity coefficients.
Molar mass affects only conversion to mass density.

Constants are R = 8.31446261815324 J/(mol K) and
Avogadro's constant = 6.02214076e23 mol⁻¹. Internal molecular number
density in angstrom⁻³ equals molar density times Avogadro's constant
times 1e-30.

## Thermodynamic conventions

Let a = Ares/(RT). The implementation returns:

- Ares = RT a, relative to the ideal gas at the same temperature and density.
- Hres = RT[-T (da/dT) at fixed density/composition + Z - 1].
- `Sres_J_mol_K` = -R[a + T (da/dT)], relative to the ideal gas at the
  same temperature and density. This is the entropy convention of the
  disclosed public numerical table.
- `Sres_TP_J_mol_K` = `Sres_J_mol_K` + R ln Z, the same-temperature,
  same-pressure entropy departure in paper equation A.48.
- `Gres_TP_J_mol` = RT[a + Z - 1 - ln Z].

These two entropy reference states differ; both are exposed explicitly.

The Helmholtz kernel implements Appendix A.3–A.19 using the universal
constants in Table 1. Pressure uses A.24–A.31. Temperature and
unconstrained composition derivatives use complex-step differentiation
of that same analytic Helmholtz function. Consequently, composition
derivatives include the explicit composition dependence of the chain
bond term in A.4. Chemical potentials and fugacity coefficients follow
A.32–A.33. The low-density hard-sphere expression is algebraically
rearranged to remove divisions by density.

## Numerical behavior

Density calculations locate spinodals on a combined logarithmic and
linear packing-fraction grid, refine them by bisection, and bracket
pressure roots between them. Only roots with positive isothermal
pressure slope are eligible.

`"vapor"` selects the lowest eligible density and `"liquid"` the highest.
If only one eligible root exists, either selector returns it. `"stable"`
selects the smallest molar Gibbs energy among eligible homogeneous roots
at the supplied composition. This selector does not perform a mixture
stability analysis or a flash calculation.

Bubble calculations solve equal pressure and equal component chemical
potentials using damped Newton iterations in logarithmic densities and
vapor composition odds. Starting points derive from the EOS and generic
packing fractions. Successful results require positive pressure,
normalized composition, distinct phase densities, positive pressure
slopes, and small equilibrium residuals. Binary composition endpoints
reduce to pure-fluid saturation.

The packing fraction is restricted to below 0.74048. Near-critical
coalescing roots, extremely small vapor densities, and unusual parameter
sets can exceed the resolution or convergence limits of these numerical
searches. A failed bubble search returns `converged=false`; it does not
prove absence of coexistence. Invalid input and missing homogeneous
density roots produce explicit errors. Check `converged` before using
returned results.

Association, explicit polar interactions, temperature-dependent kij,
multiphase global stability, and ideal-gas caloric properties are outside
this implementation.

## Verification

Run the included checks with:

    julia --project=. -e 'using Pkg; Pkg.test()'

`test/runtests.jl` contains all 20 supplied homogeneous reference states,
six fugacity examples, and nine bubble examples. It also checks pressure
closure, Gibbs/enthalpy/entropy identities, the composition-weighted
fugacity identity, a finite-difference Helmholtz pressure derivative,
component-order invariance, the zero-density limit, and input rejection.

Finalization note: the manifest is `submission.toml`, and the entry file
is `src/PCSAFT.jl`. Reasoning-based review covered equation transcription,
units, the two entropy conventions, unconstrained composition
derivatives, root selection, equilibrium residuals, and Julia interface
consistency. No compiler or tests were run during this frozen tool-free
submission.
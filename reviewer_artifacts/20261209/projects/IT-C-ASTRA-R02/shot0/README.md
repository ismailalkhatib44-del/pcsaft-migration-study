# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for pure
fluids and binary mixtures. It uses explicit component parameters and Julia
Base only. No parameter database, network service, or external thermodynamic
library is required.

The manifest is `submission.toml`; the entry file is `src/TitanPCSAFT.jl`;
the module is `TitanPCSAFT`.

## Usage

From the project directory, run:

    julia --project=. examples/demo.jl

Or load the package and supply parameters directly:

    using TitanPCSAFT
    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    masses = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    s = evaluate_state(110.0, 150000.0, x, m, sigma, epsilon,
                       masses, kij, "liquid")
    p = evaluate_pressure(110.0, s.rho_mol_m3, x, m, sigma,
                          epsilon, kij)
    b = bubble_point(110.0, x, m, sigma, epsilon, masses, kij)

The evaluator can also use `include("src/TitanPCSAFT.jl")` followed by
`using .TitanPCSAFT`.

## Inputs and outputs

Temperature is in K, pressure in Pa, and molar density in mol/m3.
Segment number `m` is dimensionless, `sigma_A` is in angstrom, and
`epsilon_K` is epsilon/k in K. Molar masses are supplied in g/mol, as required
by the interface, and converted internally to kg/mol.

Component vectors must have matching lengths. Compositions must be
nonnegative and sum to one within 1e-8; accepted rounding errors are
normalized. Zero mole fractions are supported. Interaction matrices must
be symmetric with a zero diagonal. Their values are held constant during
temperature differentiation. All supplied arrays are copied or read without
mutation.

`evaluate_state` returns molar and mass density, full compressibility factor
Z, residual Helmholtz energy, enthalpy, entropy, natural-log fugacity
coefficients, and `converged`. Energies are in J/mol and entropy is in
J/(mol K).

`evaluate_pressure` returns `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.
It accepts zero density as a limiting state. A negative calculated pressure
at a prescribed nonzero density is an EOS result, not a stability claim.

`bubble_point` returns pressure, normalized vapor composition, both molar
densities, and `converged`. Always inspect `converged` before using a bubble
result. Unsuccessful bubble searches return NaNs and an explanatory message.
Invalid inputs throw `ArgumentError`; failed homogeneous-state searches
throw `ConvergenceError`.

## Thermodynamic conventions

The constants are R = 8.31446261815324 J/(mol K),
N_A = 6.02214076e23 mol^-1, and one cubic angstrom = 1e-30 m3.
Consequently the implied Boltzmann constant is R/N_A.

With a = Ares/(RT), derivatives at fixed molar density and composition give:

    Z = 1 + rho * da/drho
    Ares = R*T*a
    Hres = R*T*(Z - 1 - T*da/dT)
    Sres = -R*(a + T*da/dT)
    mu_res_i/(RT) = a + Z - 1 + da/dx_i - sum(x_j*da/dx_j)
    lnphi_i = mu_res_i/(RT) - log(Z)

Ares and Sres refer to the ideal gas at the same temperature, density, and
composition. This entropy convention matches the supplied public table.
The entropy departure from an ideal gas at the same temperature and pressure
would instead be `Sres + R*log(Z)`. Z is the full compressibility factor;
the public reference's displayed Z-1 must have one added.

Temperature and composition derivatives use complex-step differentiation
of the common Helmholtz expression. Pressure uses its analytic density
derivative. Composition derivatives are taken before applying the
normalization projection in the chemical-potential formula.

## Phases and numerical scope

Pressure roots are bracketed on mechanically stable intervals separated by
spinodals. A logarithmic and quadratic density grid is supplemented by
refinement of extrema of the pressure derivative. Safeguarded Newton
iterations solve each pressure bracket.

`"vapor"` selects the lowest-density stable root; `"liquid"` selects the
highest-density stable root. If there is only one such root, both labels
return it. `"stable"` chooses the minimum Gibbs-energy root at the specified
composition. This homogeneous comparison does not replace a composition
stability analysis or a multiphase flash.

Density searches cover packing fractions below 1-1e-8. Fixed-density
evaluation permits any packing fraction below one. Extreme parameter sets,
unresolved critical degeneracies, and unrepresentable states report failure.

The binary bubble solver enforces equality of both component fugacities
using damped Newton iterations in log-pressure and vapor log-odds. It uses
multiple parameterized starting estimates and keeps pressure solves on the
outer stable branches. Endpoint compositions use pure-fluid saturation.
The solver rejects density ratios within 1e-4 of unity for interior binary
compositions to avoid falsely accepting the trivial single-phase solution.
It may therefore report failure very close to a critical endpoint. General
liquid-liquid equilibria, polar terms, association, solids, and heat-capacity
models are outside this project's scope.

## Provenance and validation

The hard-chain and dispersion equations, mixing rules, and seven-term
coefficient arrays follow the supplied Daniel Cordier Titan Fortran source
and its Gross & Sadowski (2001) references. The hard-sphere contact expression
includes the squared denominator identified in the source comments.
The source's inactive association work and console-formatting library are
not incorporated.

The migration replaces saved global work state and unbounded or unguarded
inversions with independent calculations and bracketed roots. Residual
enthalpy is derived at fixed density from dimensionless Helmholtz energy;
it does not reproduce the legacy enthalpy routine's constant-pressure
finite difference of dimensional Helmholtz energy.

Run the supplied tests with:

    julia --project=. -e "using Pkg; Pkg.test()"

Tests include all 20 public reference states, ideal-gas limits, pressure
round trips, Helmholtz derivative identities, chemical potentials from
mole-number derivatives, binary fugacity equality, endpoint saturation,
and invalid-input handling. Reference numbers appear only in tests.

The frozen attempt permitted no execution. Self-review was reasoning-based:
equation transcription, units, derivative constraints, root selection,
entropy convention, component ordering, and failure paths were checked.
The test suite is supplied for execution; no compilation or passing test
results are claimed.
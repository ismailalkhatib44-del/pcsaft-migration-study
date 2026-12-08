# FrozenPCSAFT

A self-contained Julia implementation of the non-associating PC-SAFT
equation of Gross and Sadowski (2001), using explicit parameters for one
or two components. It uses only Julia standard libraries.

The interoperability manifest is `submission.toml`; its entry file is
`src/FrozenPCSAFT.jl`, defining module `FrozenPCSAFT`.

## Usage

From the project directory, start Julia with `julia --project=.`:

```julia
using FrozenPCSAFT

m = [1.2414, 1.0]
sigma_A = [3.2992, 3.7039]
epsilon_K = [89.223, 150.030]
mass_g_mol = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

state = evaluate_state(
    298.15, 2e6, [0.5, 0.5], m, sigma_A, epsilon_K,
    mass_g_mol, kij, "stable")
state.converged || error(state.message)
phi = exp.(state.lnphi)

pressure = evaluate_pressure(
    298.15, state.rho_mol_m3, [0.5, 0.5],
    m, sigma_A, epsilon_K, kij)

bubble = bubble_point(
    110.0, [0.2, 0.8], m, sigma_A, epsilon_K, mass_g_mol, kij)
bubble.converged || error(bubble.message)
```

Alternatively, `include("src/FrozenPCSAFT.jl")` followed by
`using .FrozenPCSAFT` loads the same interfaces.

Inputs use K, Pa, mol/m3, angstrom for `sigma_A`, K for `epsilon_K`,
and g/mol for molar masses. Outputs use SI units. Mole fractions must be
nonnegative and sum to one within 1e-8; roundoff is normalized. Parameter
vectors must match the composition. `kij` must be finite, symmetric,
and have zero diagonal. Segment numbers may be positive nonintegers,
including values below one.

Constants are `R = 8.31446261815324 J/(mol K)` and
`N_A = 6.02214076e23 mol^-1`. One angstrom is exactly 1e-10 m.
All calculations use Float64 precision.

## Thermodynamic conventions

`Z` includes the ideal contribution of one. `Ares_J_mol` is residual
Helmholtz energy at the specified temperature and density.
`Hres_J_mol` is residual enthalpy relative to the ideal gas at the same
temperature.

The supplied public entropy rows use the fixed-density residual:
`Sres_J_mol_K = -R*(a + T*da/dT)`, where `a = Ares/(R*T)`.
This is the primary contract output. The additional
`Sres_TP_J_mol_K = Sres_J_mol_K + R*log(Z)` is the residual entropy
relative to the ideal gas at the same temperature and pressure, as in
Appendix A.48. These distinct conventions explain the public table.

Fugacity is returned as `lnphi`. Chemical potentials use unconstrained
composition derivatives at fixed total density, including the explicit
derivative of each chain weight. Temperature and composition derivatives
use complex-step differentiation of the Helmholtz expression.
Pressure uses analytic density derivatives.

## Phase calculations and failure behavior

The density solver brackets pressure roots using packing-fraction grids
and pressure extrema. It retains mechanically stable roots. `"vapor"`
selects the lowest density and `"liquid"` the highest. `"stable"` selects
the lowest Gibbs energy among homogeneous roots at the supplied
composition; this selection is not a mixture phase-split calculation.

The binary bubble solver equates pressure and both component chemical
potentials, using damped Newton iterations and multiple parameter-based
seeds. Returned phases must have positive pressure, positive mechanical
slopes, and match the liquid and vapor density branches. Binary endpoints
reduce to pure-fluid saturation.

Invalid inputs raise `ArgumentError`. Unresolved state or bubble
calculations return `converged=false` with NaN scalar outputs and a
message. Always check `converged`. Near-critical coexistence with a
density separation below 0.1% is reported unresolved. Finite root scans
and multiple seeds do not guarantee finding every possible equilibrium
for unusual parameters. Association, explicit polar contributions,
liquid-liquid equilibrium, and ideal-gas caloric models are outside scope.

Fixed-density evaluation permits negative EOS pressure and does not
claim mechanical stability. Density above the sphere close-packing
fraction is rejected.

## Self-checks and submission status

Run the included checks with:

```julia
using Pkg
Pkg.test()
```

Tests cover all 20 supplied homogeneous states, six fugacity examples,
nine bubble examples, pressure/Helmholtz consistency, residual caloric
identities, component permutation, the zero-density limit, and invalid
inputs. Public reference numbers occur only in tests.

This tool-free submission received a reasoning-based review of equations,
units, derivative constraints, entropy conventions, input validation,
and solver acceptance conditions. Compilation and tests were not executed
before freezing the artifact.
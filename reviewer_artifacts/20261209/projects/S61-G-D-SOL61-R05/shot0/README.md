# PCSAFT

Self-contained, non-associating PC-SAFT for one- and two-component systems,
based on the supplied Gross Fortran implementation and Gross–Sadowski
(2001), *Industrial & Engineering Chemistry Research* 40, 1244–1260.

The interoperability manifest is `submission.toml`. Its entry file is
`src/PCSAFT.jl`, defining module `PCSAFT` and the three required functions.
Production calculations use explicit parameters and contain no reference-case
lookup or external dependencies.

## Load and calculate

From the project directory:

```julia
include("src/PCSAFT.jl")
using .PCSAFT

# Pure methane: K, Pa, normalized mole fractions.
m = [1.0]
sigma = [3.7039]       # angstrom
epsilon = [150.03]     # epsilon/k, K
mass = [16.0425]       # g/mol
kij = zeros(1, 1)

state = evaluate_state(
    298.15, 1.0e6, [1.0], m, sigma, epsilon, mass, kij, "stable",
)

if state.converged
    pressure = evaluate_pressure(
        298.15, state.rho_mol_m3, [1.0], m, sigma, epsilon, kij,
    )
    println(state.rho_mol_m3, " ", state.Z, " ", state.lnphi)
end

# Binary propane / n-hexane bubble point at prescribed liquid composition.
bubble = bubble_point(
    300.0, [0.4, 0.6],
    [2.0020, 3.0576],
    [3.6184, 3.7983],
    [208.110, 236.770],
    [44.0956, 86.1754],
    zeros(2, 2),
)
```

The package can alternatively be loaded with `using PCSAFT` when Julia is
started using `--project=.`.

## Inputs and outputs

External temperature, pressure, and molar density use K, Pa, and mol/m³.
The segment diameter `sigma_A` explicitly uses angstrom. Energy parameters
`epsilon_K` are epsilon divided by Boltzmann's constant, in K. Molar masses
are supplied in g/mol; returned mass density uses kg/m³.

Component vectors share one ordering. Mole fractions must be finite,
nonnegative, and sum to one within `1e-8`; accepted rounding is normalized.
Parameters and masses must be finite and positive. `kij` must have matching
dimensions, be symmetric, and have a zero diagonal. No fitted bound is
imposed on finite off-diagonal interaction parameters.

`evaluate_state` returns:

- `rho_mol_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`;
- `lnphi`, the component logarithmic fugacity coefficients;
- `converged`, `message`, and `packing_fraction`;
- additional `rho_mass_kg_m3`, `Sres_PT_J_mol_K`, and `Gres_J_mol`.

`evaluate_pressure` returns `P_Pa`, `Z`, `Ares_J_mol`, and `converged`,
with mechanical-stability and packing-fraction diagnostics. Zero density
returns the ideal-gas limit. It can evaluate finite negative pressures in
unstable regions; `converged` here signifies successful evaluation, while
`mechanically_stable` indicates the pressure-slope criterion.

`bubble_point` returns `P_Pa`, normalized `y_vapor`,
`rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`, with equilibrium
residual and iteration diagnostics. A scalar binary component-1 liquid
fraction is also accepted. Pure endpoints preserve component ordering.
One-component input invokes pure saturation.

Invalid inputs raise `ArgumentError` or `DomainError`. Unsuccessful root
or equilibrium calculations return `converged=false`, NaN properties, and
a diagnostic message. Callers must check convergence before using results.

## Scientific conventions

The constants are `R = 8.31446261815324 J/(mol K)` and exact Avogadro
constant `N_AV = 6.02214076e23 mol⁻¹`; Boltzmann's constant is `R/N_AV`.
Internal molecular number density is in angstrom⁻³, with
`rho_A = rho_mol_m3 * N_AV / 1e30`.

Let `a = Ares/(RT)` and let `a_T` be its temperature derivative at fixed
molecular density and composition. The returned quantities obey

```text
Z       = 1 + eta * da/deta
Ares    = R*T*a
Hres    = R*T*(Z - 1 - T*a_T)
Sres    = -R*(a + T*a_T)
Sres_PT = Sres + R*log(Z)
Gres    = R*T*(a + Z - 1 - log(Z))
lnphi_k = a + Z - 1 - log(Z) + a_xk - sum(x_j*a_xj)
```

The required `Sres_J_mol_K` follows the density-reference entropy convention
consistent with the supplied public reference rows. Appendix A's residual
entropy at equal pressure and temperature is available separately as
`Sres_PT_J_mol_K`. Consequently `Gres = Hres - T*Sres_PT`.

The implementation retains the higher-precision Fortran dispersion
coefficients, including the multipliers defining the second-order
coefficients. It restores the documented missing reciprocal in A.11.
Composition derivatives include the direct derivative of the chain weight.
A single Helmholtz kernel and internal forward differentiation provide
consistent thermodynamic derivatives; numerical differences are used for
bubble-solver Jacobians and independent tests.

Density roots are sought below `pi/(3*sqrt(2))`, the supplied paper's
packing limit. Stationary-pressure refinement supplements a linear and
logarithmic density scan. `"vapor"` selects the lowest mechanically stable
root, `"liquid"` the highest, and `"stable"` the root with minimum
homogeneous Gibbs energy at the specified composition. A single available
root serves either requested branch. This is homogeneous root selection;
the state interface does not perform a composition-changing flash.

Bubble calculations use the prescribed liquid composition and match both
component fugacities to the lowest-density mechanically stable vapor
branch. Damped iteration, multiple initial estimates, and pure saturation
endpoint handling are included. A distinct density pair is required.
Absent, critical, or unresolved equilibria can return nonconvergence.

Association, explicit polar contributions, and ideal-gas caloric terms
are outside scope. All residual properties are molar.

## Self-checks

Run the standard-library test suite:

```text
julia --project=. test/runtests.jl
```

The tests include all 20 supplied public states, pressure round trips,
independent Helmholtz derivatives, chemical-potential consistency,
entropy/Gibbs identities, component permutation, dilute limits, bubble
fugacity equality, pure endpoints, and input/failure handling. Reference
identifiers and expected values appear only in test fixtures. Comparison
tolerances account for displayed reference precision and legacy constants.

Finalization note: `submission.toml` identifies `src/PCSAFT.jl` and module
`PCSAFT`. Equation, unit, interface, and failure-path reviews were performed
by reasoning from the supplied material. No tools, compilation, or numerical
tests were executed before this artifact was frozen.
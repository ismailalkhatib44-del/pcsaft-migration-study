# PCSAFT

Self-contained Julia implementation of nonassociating PC-SAFT for one or two
components. All calculations use explicit parameters. There are no external
packages, executables, services, or thermodynamic lookup tables.

The interoperability manifest is `submission.toml`. It names entry file
`src/PCSAFT.jl`, module `PCSAFT`, and functions `evaluate_state`,
`evaluate_pressure`, and `bubble_point`. Julia 1.9 or later is supported.

## Usage

From the project root, run `julia --project=. examples/usage.jl`.

In Julia:

```julia
using PCSAFT

s = evaluate_state(
    298.15, 1e6, [1.0],
    [1.0], [3.7039], [150.03], [16.0425], zeros(1, 1), "stable",
)

if s.converged
    pressure = evaluate_pressure(
        298.15, s.rho_mol_m3, [1.0],
        [1.0], [3.7039], [150.03], zeros(1, 1),
    )
    phi = exp.(s.lnphi)
end

b = bubble_point(
    300.0, [0.5, 0.5],
    [2.0020, 3.0576], [3.6184, 3.7983], [208.11, 236.77],
    [44.0956, 86.1754], zeros(2, 2),
)
```

Function arguments follow the frozen contract exactly. Inputs use K, Pa,
dimensionless mole fractions and segment numbers, angstrom for `sigma_A`,
K for `epsilon_K = epsilon/k`, and g/mol for molar mass. Outputs use mol/m3,
kg/m3, J/mol, and J/(mol K). Molar mass only affects mass density.

Vectors must have matching length, one or two components, and finite values.
Temperature, pressure inputs, component parameters, and molar masses must be
positive. Compositions must be nonnegative and sum to one within 1e-8; accepted
roundoff is normalized. `kij` must be finite, symmetric, and have zero diagonal.
No empirical range is imposed on its off-diagonal entries. Fixed-density
evaluation accepts zero density and rejects densities above close packing.

Invalid inputs raise `ArgumentError` or `DomainError`. Numerical failures return
`converged=false`, NaN property fields, and a message. Always inspect this flag.

## Returned values and conventions

`evaluate_state` returns the required `rho_mol_m3`, total `Z`, `Ares_J_mol`,
`Hres_J_mol`, `Sres_J_mol_K`, `lnphi`, and `converged`. It also returns mass
density, calculated pressure, residual Gibbs energy, pressure slope, and
`Sres_P_J_mol_K`. Fugacity coefficients are `exp.(lnphi)`.

`evaluate_pressure` returns `P_Pa`, total `Z`, `Ares_J_mol`, and `converged`,
plus pressure slope and a mechanical-stability flag. A finite fixed-density
evaluation can be mechanically unstable and can have negative pressure.

The public fixture's displayed compressibility field is Z-1; this project
returns Z including the ideal contribution.

Let `a = Ares/(RT)`, with `a_T` evaluated at fixed molar density and composition:

- `Hres/(RT) = -T*a_T + Z - 1`.
- `Sres_J_mol_K/R = -T*a_T - a`, relative to an ideal gas at the same T,density.
- `Sres_P_J_mol_K/R = -T*a_T - a + log(Z)`, relative to an ideal gas at the same T,P.
- `Gres/(RT) = a + Z - 1 - log(Z) = sum(x .* lnphi)`.

The required entropy field uses the density-reference convention inferred from
the supplied public values. Appendix A.48 and the Fortran H_EOS routine instead
provide the pressure-reference entropy, available in the separate field.
Consequently `Hres - T*Sres_P_J_mol_K` equals `Gres_J_mol`; substituting the
density-reference entropy would omit the pressure-reference correction.

For `"vapor"` and `"liquid"`, state evaluation selects the lowest and highest
mechanically admissible density roots. With one such root both requests return
that root. `"stable"` selects the smallest Gibbs energy among those homogeneous
roots at the specified composition. It does not perform global mixture
phase-stability analysis or a flash calculation.

`bubble_point` returns pressure, normalized `y_vapor`, both molar densities,
`converged`, and the maximum logarithmic fugacity residual. Pure fluids and
binary pure endpoints are supported through EOS saturation calculations.
A positive liquid/vapor density contrast is required; a collapsed homogeneous
solution is rejected. Supercritical or unresolved saturation returns failure.
Bubble calculations address vapor-liquid equilibrium, not liquid-liquid
equilibrium. Near-critical coalescence, very small saturation pressures,
unusual multiple coexistence branches, and extreme Float64 parameters can
prevent convergence; failure is explicit.

## Scientific implementation

The equations come from the supplied Gross and Sadowski paper, *Ind. Eng. Chem.
Res.* 2001, 40, 1244-1260, especially Appendix A, and the supplied Gross Fortran
routine. Universal coefficients retain the Fortran precision, including its
integer factors in the second-order coefficient table.

The hard-chain reference and both dispersion orders are implemented in reduced
Helmholtz energy. The documented A.11 correction is applied: C1 is the reciprocal
of the displayed expression. Unlike-pair dispersion uses the original sigma
parameters, not the temperature-dependent hard-sphere diameters.

An internal derivative type propagates first derivatives and the second density
derivative. Composition derivatives hold other fractions and molar density
fixed before the chemical-potential projection; they are not normalized during
differentiation. The chain prefactor's explicit composition derivative is
included. Temperature derivatives hold density fixed rather than packing
fraction fixed. Horner polynomial evaluation and a rearranged hard-sphere energy
give a regular zero-density limit.

Density search samples pressure slopes and refines local slope extrema to
resolve narrow spinodal intervals, then uses safeguarded Newton/bisection on
monotonic pressure intervals. Accepted roots reproduce the requested pressure.
Bubble calculations combine EOS-derived pure saturation estimates, damped
two-variable Newton refinement, vapor-composition iteration, and pressure
continuation/bracketing. All final properties are evaluated at accepted
densities.

Constants are `R = 8.31446261815324 J/(mol K)`,
`NA = 6.02214076e23 mol^-1`, and `kB = R/NA`.
One angstrom is exactly 1e-10 m. Close packing is pi/(3*sqrt(2)).
The legacy rounded R and NA constants are replaced by these stated constants.

## Self-checks and finalization record

Run `julia --project=. test/runtests.jl`, or
`julia --project=. -e 'using Pkg; Pkg.test()'`.

Tests include all 20 supplied public states with tolerances accommodating their
display precision; pressure/state round trips; ideal-gas limits; invalid inputs;
component permutation and pure endpoints; pressure and temperature derivative
identities; Gibbs/fugacity/entropy identities; density branch selection; pure
saturation; and binary bubble fugacity and pressure residuals. Public component
names and expected rows exist only in test fixtures, not in the implementation.

The project received a reasoning-based review of equation transcription,
derivative directions, units, entropy conventions, interfaces, and failure
handling. No tools, compilation, or numerical tests were executed in the frozen
conversation. The executable self-checks are included for the runner and are
not claimed to have passed.
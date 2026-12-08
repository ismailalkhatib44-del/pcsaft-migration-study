# PCSAFT

Self-contained Julia implementation of non-associating Gross–Sadowski
PC-SAFT. Component parameters and binary interactions are explicit inputs.
Only the Julia standard library is used. Julia 1.9 or newer is supported.

The evaluator entry points are declared in `submission.toml`; the module
entry file is `src/PCSAFT.jl`.

## Usage

Start Julia with `julia --project=.` and use:

    using PCSAFT

    x = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    s = evaluate_state(298.15, 2.0e6, x, m, sigma, epsilon,
                       mass, kij, "stable")
    @assert s.converged
    s.rho_mol_m3, s.Z, s.phi

    q = evaluate_pressure(298.15, s.rho_mol_m3,
                          x, m, sigma, epsilon, kij)

    b = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)
    @assert b.converged
    b.P_Pa, b.y_vapor, b.rho_liquid_mol_m3, b.rho_vapor_mol_m3

The module can also be loaded directly with
`include("src/PCSAFT.jl"); using .PCSAFT`.

Inputs use kelvin, pascal, mol/m³, segment diameter in angstrom, energy
parameter epsilon/k in kelvin, and molar masses in g/mol. Energies are
J/mol; entropies are J/(mol K). Mass density is returned in kg/m³.
Mole fractions must be nonnegative and sum to one within 1e-8; only this
roundoff discrepancy is normalized. Parameter vectors must have matching
lengths. Positive, finite segment numbers, diameters, energies, and molar
masses are required. The interaction matrix must be symmetric, finite,
and have zero diagonal.

`R = 8.31446261815324 J/(mol K)` and
`N_A = 6.02214076e23 mol^-1`; Boltzmann's constant is `R/N_A`.
An external molar density is multiplied by `N_A*1e-30` to obtain
molecular number density in inverse cubic angstrom.

## Returned quantities and entropy convention

`Z` is the full compressibility factor, including the ideal contribution
of one. `Ares_J_mol` is the residual molar Helmholtz energy relative to an
ideal gas at the same temperature, density, and composition.
`Hres_J_mol` is the residual molar enthalpy.

The supplied public entropy numbers follow the same-temperature,
same-density convention. Accordingly:

- `Sres_J_mol_K` and `Sres_TV_J_mol_K` equal
  `R*(-T*da/dT - a)`, with `a = Ares/(R*T)`.
- `Sres_TP_J_mol_K` uses the same-temperature, same-pressure reference
  from paper equation A.48: `Sres_TV + R*log(Z)`.
- `Gres_J_mol` is the same-temperature, same-pressure residual Gibbs
  energy, satisfying `Gres = Hres - T*Sres_TP`.
- `phi` and `lnphi` are pressure-based component fugacity coefficients:
  `f_i = x_i*phi_i*P`.

This entropy distinction is necessary to reconcile the public table with
Appendix A. For example, the public methane rows satisfy
`T*Sres = Hres - Ares - R*T*(Z-1)`, within displayed rounding.
Both conventions are therefore exposed explicitly.

## Numerical behavior

All thermodynamic properties originate from one residual Helmholtz
function. A small internal second-order differential-number implementation
provides analytic density derivatives and directional temperature and
composition derivatives, without external automatic-differentiation
dependencies or finite differences in reported thermodynamic properties.

Density inversion first locates isotherm stationary points, then solves
pressure on mechanically stable intervals with safeguarded Newton steps
and bisection. `"vapor"` selects the lowest-density stable root,
`"liquid"` selects the highest-density stable root, and `"stable"`
minimizes homogeneous molar Gibbs energy among these roots. A single
stable root can be returned for either phase request. This selection is
not a multicomponent global phase-stability or flash calculation.

The binary bubble solver solves equality of pressure and both chemical
potentials using logarithmic densities and a normalized composition
parameterization. Its numerical Jacobian differentiates the equilibrium
residuals, whose underlying thermodynamic derivatives are analytic.
Damped Newton steps, regularized fallback steps, and generic restarts are
used. The final solution must have distinct positive phase densities,
positive compressibilities, mechanically stable phases, and the requested
outer liquid/vapor density branches. Pure saturation and binary pure
endpoints are supported.

Invalid inputs throw descriptive exceptions. Unresolved density or
equilibrium calculations return `converged=false` with a message and NaN
result fields. Always inspect `converged`. Fixed-density evaluation
accepts zero density and returns its exact ideal-gas limit; it can also
evaluate negative-pressure or mechanically unstable portions of an
isotherm. It rejects packing fractions at or above close packing.

Stationary-point searches use a finite density mesh. Extremely narrow
critical regions, exotic parameters producing singular EOS terms, or
equilibrium solutions outside the physical packing range may fail.
Bubble results with a relative liquid/vapor density difference below
1e-4 are intentionally not certified as distinct phases.

## Scientific source and migration decisions

The implementation uses the supplied Gross Fortran source and
Gross and Sadowski, Industrial & Engineering Chemistry Research 40
(2001), 1244–1260, DOI 10.1021/ie0003887.

The hard-chain and dispersion Helmholtz contributions follow Appendix A.
The full-precision source coefficients are retained, including the
multipliers in the source's second-order dispersion coefficient table.
Lorentz–Berthelot combination rules use the supplied symmetric kij.

The reciprocal in equation A.11 is implemented, as specified in the
Fortran correction. Differentiating the full chain expression includes
the direct composition derivative of its component weights, which is
absent from the printed equation A.35. Temperature differentiation is
performed at fixed molecular density, not fixed packing fraction.

The migration removes COMMON blocks, fixed component limits in
homogeneous calculations, interactive input, uninitialized driver and
caloric outputs, and uncontrolled density iteration. The driver is
replaced by callable functions; no unavailable `parame.inp` is assumed.
Association, electrostatic terms, and a general LLE or flash solver are
outside this project's scope.

## Checks and finalization note

Run the included checks with:

    julia --project=. test/runtests.jl

Alternatively, use `julia --project=. -e 'using Pkg; Pkg.test()'`.

Tests cover all 20 disclosed homogeneous references, six fugacity
references, nine bubble references, thermodynamic identities,
independent finite-difference checks, component permutation, the
zero-density limit, invalid inputs, and pure saturation endpoints.
Reference numbers are confined to tests.

Reasoning-based self-review checked the coefficient transcription,
density units, Helmholtz derivatives, composition projection, entropy
reference distinction, root selection, and equilibrium residuals.
No compilation or tests were executed: this submission was prepared
under the requested tool-free envelope. The frozen manifest is
`submission.toml`, and its entry file is `src/PCSAFT.jl`.
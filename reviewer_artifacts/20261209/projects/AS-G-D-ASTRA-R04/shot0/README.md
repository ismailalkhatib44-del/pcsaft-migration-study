# PCSAFT

A self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT equation of state for one or two components. Component parameters are
explicit inputs. There is no runtime component database, external property
library, executable, network request, or reference-result lookup.

The only runtime dependency is Julia's `LinearAlgebra` standard library.
Julia 1.9 or later is supported.

## Loading and interfaces

From the project directory:

    julia --project=.

Then:

    using PCSAFT

The evaluator can alternatively include `src/PCSAFT.jl` and access
`PCSAFT.evaluate_state`, `PCSAFT.evaluate_pressure`, and `PCSAFT.bubble_point`.
These names are declared in `submission.toml`.

All inputs use SI except `sigma_A`, in angstrom, and `molar_mass_g_mol`, in
g/mol as required by the interface. Segment energy `epsilon_K` means epsilon/k
in kelvin. `m` is dimensionless. Composition and parameter vectors share the
same component order. `kij` is a symmetric matrix with zero diagonal.

Example homogeneous methane state:

    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    mass = [16.0425]
    kij = zeros(1, 1)
    state = evaluate_state(
        298.15, 1.0e6, [1.0], m, sigma, epsilon, mass, kij, "stable"
    )
    state.converged
    state.rho_mol_m3
    state.lnphi

Example pressure at an explicit density:

    fixed = evaluate_pressure(
        298.15, 400.0, [1.0], m, sigma, epsilon, kij
    )
    fixed.P_Pa

Example binary bubble point:

    bubble = bubble_point(
        330.0, [0.5, 0.5],
        [2.0020, 3.0576],
        [3.6184, 3.7983],
        [208.11, 236.77],
        [44.0956, 86.1754],
        zeros(2, 2)
    )
    bubble.converged
    bubble.P_Pa
    bubble.y_vapor

Always check `converged` before using results.

## Outputs and reference conventions

`evaluate_pressure` returns `P_Pa`, total `Z`, `Ares_J_mol`, and `converged`.
It also returns packing fraction `eta` and a diagnostic `message`. Zero
density has P = 0, Z = 1, and Ares = 0. An explicit density can represent an
unstable state and can produce negative EOS pressure; this interface does
not select a phase.

`evaluate_state` returns:

- `rho_mol_m3`: molecular molar density in mol/m³.
- `rho_mass_kg_m3`: density in kg/m³.
- `Z`: total compressibility factor, P/(rho R T).
- `Ares_J_mol`: residual Helmholtz energy at equal T and density.
- `Hres_J_mol`: residual enthalpy in J/mol.
- `Sres_J_mol_K`: residual entropy at equal T and density.
- `Sres_TP_J_mol_K`: residual entropy at equal T and pressure.
- `Gres_J_mol`: residual Gibbs energy at equal T and pressure.
- `lnphi`: natural logarithms of component fugacity coefficients.
- `converged`, `message`, `eta`, and `pressure_relative_residual`.

The supplied public entropy values are consistent, within their displayed
precision, with the density-reference convention. Therefore the required
`Sres_J_mol_K` field uses that convention. Appendix A.48 and the legacy
`H_EOS` routine instead use the pressure-reference entropy, also returned
explicitly:

    Sres_TP = Sres + R * log(Z)

Consequently:

    Gres = Hres - T * Sres_TP

For reduced Helmholtz energy a = Ares/(R T), the implemented identities are:

    Z = 1 + rho * da/drho
    Hres = R*T * (-T*da/dT + Z - 1)
    Sres = R * (-T*da/dT - a)
    Gres = R*T * (a + Z - 1 - log(Z))

Temperature derivatives hold density and composition fixed. The public
reference's displayed “compressibility factor” is Z - 1; this implementation
always returns total Z.

`bubble_point` returns `P_Pa`, normalized `y_vapor`,
`rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`, plus residual
diagnostics and a message. A binary parameter set is required. Liquid
compositions `[1, 0]` and `[0, 1]` reduce to pure-component saturation.
Equal phase compositions are allowed when the densities are distinct.

## Equations and implementation

The scientific basis is the supplied Gross and Sadowski paper,
*Industrial & Engineering Chemistry Research* 40 (2001), 1244–1260,
particularly Appendix A, together with the supplied `PC_SAFT_PROP.f`.

The kernel includes hard-sphere, chain, and first- and second-order dispersion
terms. It uses temperature-dependent diameters, Lorentz–Berthelot combining
rules, and the full-precision universal constants from the Fortran source.
The original multipliers in the b coefficient table are applied exactly once.

The missing reciprocal in the printed second expression of A.11 is restored.
Differentiating the complete chain term includes the explicit
`-(m_k - 1) * log(g_kk)` contribution missing from printed A.35. The dispersion
derivative is obtained from the dispersion energy, avoiding the incorrect
superscript on the left side of printed A.38.

An internal second-order directional differentiation type operates on the
same Helmholtz kernel for all properties. Composition derivatives are taken
with independent mole fractions before applying A.33. They do not normalize
the perturbed composition. Horner polynomial evaluation and a rearrangement
of the hard-sphere energy remove artificial zero-density singularities.

Constants are:

- R = 8.31446261815324 J/(mol K), as required by the contract.
- N_A = 6.02214076e23 mol⁻¹, the exact SI Avogadro constant.
- Molecular density in Å⁻³ = molar density in mol/m³ times N_A times 1e-30.
- Julia's floating-point value of pi.

The legacy source instead uses R = 8.31441 and N_A = 6.022045e23.
Those older constants are not used for calculations here.

## Solvers and failure behavior

Density solving scans packing fraction, refines stationary pressures, and
uses safeguarded Newton iterations within mechanically stable branches.
The supported domain ends just below pi/(3 sqrt(2)), following the supplied
paper's fluid packing limit.

`"vapor"` chooses the lowest located mechanically stable density root;
`"liquid"` chooses the highest. If only one root exists, both select it.
`"stable"` minimizes residual Gibbs energy over the located mechanically
stable roots at the specified composition. This is homogeneous root selection,
not a composition stability test or a multiphase flash.

Bubble calculations solve equality of both component fugacities in logarithmic
pressure and a logistic vapor-composition variable. EOS-derived pure saturation
pressures supply initial estimates when available. Multiple starts, damping,
and regularization provide fallbacks. The vapor lies on the branch connected
to zero density. Success requires pressure and fugacity closure and distinct,
mechanically stable phase densities.

The implementation does not guarantee discovery of every root arbitrarily
close to criticality or an exhaustive global phase diagram. It does not
implement association, polar terms, liquid-liquid equilibrium, or a general
flash. Unresolved near-critical states, saturation pressures below numerical
resolution, and failed bubble iterations return `converged=false` with NaN
property fields and a diagnostic message.

Malformed dimensions, nonfinite inputs, nonpositive T or specified P, invalid
compositions, and invalid component parameters raise clear argument errors.
Explicit densities outside the supported packing domain raise `DomainError`.
Mole fractions must sum to one within 1e-8; accepted rounding differences are
normalized. Zero mole fractions are supported. Inputs are not mutated.

## Included verification

Run the standard-library tests from the project directory:

    julia --project=. test/runtests.jl

Or:

    julia --project=. -e 'using Pkg; Pkg.test()'

The tests include:

- All 20 supplied public states using the frozen parameter fixtures.
- Zero-density and dilute limits, validation, and density-pressure round trips.
- Caloric identities and independent finite differences of temperature,
  density, and total residual Helmholtz energy with respect to mole numbers.
- Component permutation and pure-component limits.
- Binary bubble fugacity and pressure closure, pure saturation endpoints,
  and rejection of an above-critical pure endpoint.

The public CSV is validation data only. Its values are rounded; test tolerances
also allow small differences associated with the prescribed modern constants.
No public identifier or reference row is consulted by the EOS implementation.

## Delivery and verification status

Manifest: `submission.toml`.
Entry file: `src/PCSAFT.jl`.
Module: `PCSAFT`.

This project was composed and reviewed by reasoning using only the supplied
material. No tools, compiler, Julia runtime, external service, or evaluator
were used. The self-checks above are included but have not been executed;
compilation and numerical agreement remain unverified at delivery.
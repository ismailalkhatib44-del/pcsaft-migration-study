# PCSAFT

Self-contained Julia implementation of the non-associating PC-SAFT equation of
Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001),
1244–1260, using the supplied paper and frozen interoperability contract.

The implementation accepts explicit parameters for one or two components.
Association, polar contributions, compound-name databases, fitted case
identification, and external thermodynamic libraries are absent. The only
runtime dependency is Julia's LinearAlgebra standard library.

## Loading and discovery

From the project directory, start Julia with:

    julia --project=.

Then:

    using PCSAFT

Alternatively, include src/PCSAFT.jl and use .PCSAFT.

The evaluator entry is specified in submission.toml:

- Entry file: src/PCSAFT.jl
- Module: PCSAFT
- State function: evaluate_state
- Pressure function: evaluate_pressure
- Bubble function: bubble_point

Julia 1.6 or later is supported by the source syntax.

## Units and inputs

All functions use K, Pa, mol/m³, J/mol, and J/(mol K). The explicit exceptions
are sigma_A, in angstrom, and molar_mass_g_mol, in g/mol, as required by the
interface. The additional mass-density output is kg/m³.

The parameter vectors are:

- m: positive segment numbers, including valid values below one.
- sigma_A: positive segment diameters.
- epsilon_K: positive epsilon/k values in kelvin.
- x: nonnegative mole fractions whose sum is one.
- kij: finite symmetric matrix with zero diagonal.

Composition roundoff within 1e-8 is normalized. Other composition errors are
rejected. Interaction symmetry and diagonal roundoff are checked at approximately
1e-12. Inputs are copied; caller arrays are not modified.

Constants are R = 8.31446261815324 J/(mol K) and
N_AV = 6.02214076e23 mol⁻¹. Molecular density in Å⁻³ equals molar density
multiplied by N_AV × 1e-30. The implied Boltzmann constant is R/N_AV.
There is no additional temperature dependence assigned to kij.

## Homogeneous state

A methane example:

    x = [1.0]
    m = [1.0000]
    sigma = [3.7039]
    epsilon = [150.030]
    mass = [16.0425]
    kij = zeros(1, 1)
    q = evaluate_state(298.15, 1.0e6, x, m, sigma, epsilon, mass, kij, "stable")

Required result fields are rho_mol_m3, Z, Ares_J_mol, Hres_J_mol,
Sres_J_mol_K, lnphi, and converged. Additional fields include P_Pa,
rho_mass_kg_m3, Sres_TP_J_mol_K, and message.

"vapor" selects the lowest-density admissible pressure root; "liquid" selects
the highest. With a single admissible root, both select that root. "stable"
selects the minimum molar Gibbs energy among admissible homogeneous roots at
the requested composition. This is homogeneous root selection, not a
mixture stability test or a flash calculation.

The reported Z is total compressibility, including the ideal-gas contribution.
The supplied EgiChem field labelled compressibility factor represents Z-1.

## Residual-property conventions

Write a = Ares/(RT), with derivatives taken at fixed molar density and
composition unless otherwise stated. The implementation uses:

    Z = 1 + rho * da/drho
    Hres/(RT) = -T * da/dT + Z - 1
    Sres_TV/R = -a - T * da/dT
    Sres_TP/R = -a - T * da/dT + log(Z)

Ares is residual Helmholtz energy relative to the ideal gas at the same T,
density, and composition. Enthalpy has the usual ideal-gas reference at the
same temperature.

Sres_J_mol_K reports Sres_TV, matching the supplied public numerical table.
Sres_TP_J_mol_K separately reports the pressure-reference entropy of paper
equation A.48. These conventions differ by R*log(Z); they are not
interchangeable. For example, the PUB-03 entropy is consistent with the
fixed-volume convention.

Fugacity coefficients follow equations A.32–A.33. Unconstrained composition
derivatives are projected using subtraction of sum(x .* da/dx). Consequently:

    sum(x .* lnphi) = a + Z - 1 - log(Z)

The logarithms are returned directly to avoid overflow from exponentiation.

## Fixed-density pressure

    p = evaluate_pressure(298.15, 400.0, x, m, sigma, epsilon, kij)

Results are P_Pa, Z, Ares_J_mol, converged, and message.
Zero density returns P = 0, Z = 1, and Ares = 0 exactly.
This function evaluates homogeneous states without imposing mechanical
stability. A negative calculated pressure can therefore be a valid evaluation
of the EOS at the supplied density.

## Binary bubble point

A propane/n-hexane example:

    xL = [0.5, 0.5]
    m = [2.0020, 3.0576]
    sigma = [3.6184, 3.7983]
    epsilon = [208.110, 236.770]
    mass = [44.0956, 86.1754]
    kij = zeros(2, 2)
    b = bubble_point(300.0, xL, m, sigma, epsilon, mass, kij)

Results are P_Pa, normalized y_vapor, rho_liquid_mol_m3,
rho_vapor_mol_m3, converged, and message. Successful results additionally
include max_log_fugacity_residual.

The solver enforces equal pressures and equal component fugacities using
log-density and log-composition-ratio variables. It uses damped Newton steps
with central numerical differences for the outer nonlinear Jacobian.
Thermodynamic derivatives within each residual evaluation use internal
forward-mode differentiation.

Initial estimates come from pure saturation when available, the liquid
fugacity estimate of vapor composition, and a parameter-dependent pressure
scan. Pure-composition endpoints use pure-fluid saturation. A one-component
call is also accepted as a saturation calculation.

A successful binary result must have distinct liquid and vapor densities,
positive common pressure, positive mechanical slopes, and independent
confirmation of the liquid and vapor pressure roots. Equal liquid and vapor
compositions are permitted when densities differ, as at an azeotrope.
The calculation is a vapor-liquid coexistence solver, not a global
liquid-liquid-vapor equilibrium or tangent-plane stability calculation.

## Numerical implementation

The Helmholtz kernel implements Appendix A.3–A.19 and the analytical
compressibility equations A.24–A.31. Table 1 supplies the universal polynomial
coefficients. Berthelot-Lorentz combining rules use the explicit symmetric kij.

Density-independent moment ratios remove removable zero-density singularities
from the hard-sphere energy. log1p is used in the chain and hard-sphere terms.
Polynomial values and derivatives of eta*I are evaluated by Horner recurrence.

Temperature and composition derivatives come from differentiating the complete
Helmholtz expression. In particular, the derivative of the explicit x factor
in the chain term is included; this contributes
-(m_k-1)*log(g_kk), absent from printed equation A.35.
The dispersion derivative is taken from the dispersion energy, correcting the
hard-sphere label on the left of printed equation A.38.

Density searching combines logarithmic and linear packing-fraction grids,
pressure-slope zeros, refinement of narrow slope extrema, and bracketed roots.
Packing fractions must remain below pi/(3*sqrt(2)). Roots with negative
mechanical slope are excluded, with a small numerical tolerance at a stationary
point. Pressure residuals are checked before any root is accepted.

The finite search and Float64 arithmetic cannot guarantee discovery of every
root for all extreme parameter combinations. Near criticality or at very low
saturation pressures, distinct-phase calculations can become ill-conditioned.
Unsuccessful searches are reported rather than replaced by guessed results.

## Failure behavior

Invalid dimensions, nonfinite inputs, nonpositive physical parameters,
nonpositive requested state pressure, negative density, invalid composition,
and invalid interaction matrices raise ArgumentError.

Numerical failure returns converged = false, NaN numerical fields, and a
diagnostic message. Always check converged before consuming a result.
A failed coexistence search means no verified solution was found by this
solver; it is not a proof that coexistence is absent.

## Self-checks and provenance

Run the supplied checks with:

    julia --project=. test/runtests.jl

or use the standard package test command:

    julia --project=. -e 'using Pkg; Pkg.test()'

test/public_reference.csv reproduces the 20 supplied reference rows, with
temperatures and pressures converted to SI. Component indices in this
test-only fixture refer to nitrogen, methane, propane, and n-hexane using the
supplied frozen parameter values. The thermodynamic module never reads these
fixtures or recognizes case identifiers.

The tests cover reference values with tolerances allowing displayed rounding,
pressure closure, residual-property identities, independent finite-difference
derivatives, permutation invariance, dilute limits, pure endpoints, invalid
inputs, and binary coexistence residuals. Bubble checks use equilibrium
identities because no numerical bubble reference was supplied.

Final delivery note: the discovery manifest is submission.toml and its entry
file is src/PCSAFT.jl. Equations, conventions, interface fields, coefficient
indexing, and unit conversions received a reasoning-based review. No compiler,
runtime, external tools, or evaluator feedback was available during preparation.
The included tests have not been executed, and numerical agreement is not
claimed as an observed result.
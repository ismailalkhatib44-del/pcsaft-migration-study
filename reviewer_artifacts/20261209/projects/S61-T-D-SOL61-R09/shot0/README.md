# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for one or
two components. Parameters are supplied explicitly; the numerical library
contains no component database or reference-state lookup.

The evaluator manifest is `submission.toml`. It identifies module
`TitanPCSAFT`, entry file `src/TitanPCSAFT.jl`, and the functions
`evaluate_state`, `evaluate_pressure`, and `bubble_point`.

Julia 1.9 or later is supported. The library uses Base only; the tests use
the standard-library `Test` module. No dependency installation is needed.

## Usage

Start Julia from the project directory:

    julia --project=.

Then load the package and specify parameters in component order:

    using TitanPCSAFT
    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

Calculate a homogeneous state:

    s = evaluate_state(298.15, 2e6, x, m, sigma, epsilon, mass, kij, "stable")
    s.converged
    s.rho_mol_m3
    s.Z
    s.lnphi

Evaluate pressure at imposed molar density:

    p = evaluate_pressure(298.15, s.rho_mol_m3, x, m, sigma, epsilon, kij)

Calculate an isothermal binary bubble point:

    b = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)
    b.converged
    b.P_Pa
    b.y_vapor

All results are named tuples. Always inspect `converged` before using their
numerical values. Invalid inputs raise an explanatory error. An unsuccessful
numerical calculation returns `converged=false`, diagnostic `message`, and
NaN numerical outputs.

## Inputs and outputs

Temperatures are K, pressures Pa, molar densities mol/m3, mass densities
kg/m3, molar energies J/mol, and molar entropies J/(mol K). Input
`molar_mass_g_mol` is in g/mol, as required by the interface.
`sigma_A` is in angstrom and `epsilon_K` means epsilon divided by Boltzmann's
constant, in K. Segment number `m` need not be an integer or exceed one.

Composition must be nonnegative and sum to one within 1e-8. Roundoff within
that tolerance is normalized. `kij` must be finite, symmetric, and have a
zero diagonal; symmetry and diagonal roundoff within 1e-12 is reconciled.
All component vectors and matrix dimensions must agree.

`evaluate_state` accepts `"vapor"`, `"liquid"`, or `"stable"`. Vapor selects
the lowest-density mechanically admissible root, liquid the highest-density
root, and stable the root of minimum molar Gibbs energy at the supplied
composition. A single admissible root may serve either phase request.
This is homogeneous root selection, not a composition-changing flash.

State results include the five required thermodynamic fields, `lnphi`, and
`converged`. Additional fields include `rho_mass_kg_m3`,
`Sres_PT_J_mol_K`, `Gres_J_mol`, `mu_res_over_RT`, and `eta`.
`Z` is the full compressibility factor. The public reference column
originally displayed as compressibility factor was Z minus one.

`evaluate_pressure` returns `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.
It evaluates the imposed homogeneous density without phase selection.
An unstable imposed density can produce negative pressure.
The supported packing fraction is strictly between zero and the
close-packing bound pi/(3 sqrt(2)); numerical density searches remain
slightly below that bound.

`bubble_point` returns `P_Pa`, normalized `y_vapor`,
`rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`.
It checks pressure closure, equal component fugacities, and distinct phase
densities. Pure-composition endpoints are evaluated through pure-fluid
saturation; one-component inputs are also accepted by this function.
A missing saturation or an unresolved equilibrium is reported as failure.

## Thermodynamic conventions

Let a = Ares/(RT). Temperature derivatives hold molecular number density
and composition fixed. Composition derivatives vary each mole fraction
independently at fixed number density, then apply the chemical-potential
composition correction.

The implementation uses:

    Z = 1 + rho * da/drho
    Hres/(RT) = -T * da/dT + Z - 1
    Sres/R = -a - T * da/dT
    Sres_PT/R = Sres/R + log(Z)
    Gres/(RT) = a + Z - 1 - log(Z)
    lnphi_i = a + Z - 1 + da/dx_i - sum(x_j * da/dx_j) - log(Z)

`Sres_J_mol_K` uses the ideal gas at the same volume and temperature.
This convention is consistent with the supplied public entropy rows.
`Sres_PT_J_mol_K` uses the ideal gas at the specified pressure and
temperature, corresponding to Appendix A.47-A.48.

The gas constant is exactly the requested
R = 8.31446261815324 J/(mol K).
Avogadro's constant is N_A = 6.02214076e23 mol^-1.
One angstrom is 1e-10 m. Number density in molecules/angstrom^3 is therefore
molar density multiplied by N_A * 1e-30. The corresponding Boltzmann
constant, if needed, is R/N_A; pressure is evaluated directly as ZRTc.

Association, polar contributions, ideal-gas heat capacities, and the
legacy auxiliary solid-property routines are outside this project.

## Scientific basis and review

The Helmholtz model and universal coefficients follow
[Gross and Sadowski (2001)](https://doi.org/10.1021/ie0003887), particularly
Table 1 and Appendix A. The supplied Titan Fortran implementation by
Daniel Cordier provided implementation context; the supplied
[Cordier et al. (2021) material](https://arxiv.org/abs/2107.06348) supplied
the Titan parameter conventions.

The hard-sphere contact expression uses the squared denominator in A.7.
C1 is the reciprocal compressibility expression. Differentiating the chain
Helmholtz term retains the direct composition derivative omitted from
printed A.35. Residual enthalpy is obtained from the reduced Helmholtz
energy at fixed density, rather than the legacy constant-pressure
difference of dimensional Helmholtz energy.

Pressure roots use analytic pressure slopes, spinodal bracketing, and
safeguarded Newton refinement. Refinement of slope extrema improves
resolution of narrow branches. Bubble calculations use damped Newton
iteration in logarithmic pressure and vapor-composition log odds, with
multiple starting estimates. Finite precision and nonlinear convergence
can prevent a result near a critical point or at extreme parameters;
such calculations are reported as unsuccessful.

## Self-checks

Run the included checks with:

    julia --project=. test/runtests.jl

The suite includes all 20 supplied public reference states with tolerances
for displayed rounding, pressure round trips, thermodynamic derivative
identities, both entropy conventions, component-order invariance,
molar-mass independence of molar properties, dilute limits, invalid inputs,
and Titan binary bubble and endpoint closure.

The public rows are validation fixtures only and are not accessed by the
library. Their source is the supplied EgiChem frozen reference capture,
dated 2026-08-21; temperatures and pressures have been converted to SI.

Finalization note: `submission.toml` points to `src/TitanPCSAFT.jl`.
A reasoning-based consistency review was performed. No compilation,
runtime self-checks, or evaluator execution was available during this
tool-free submission.
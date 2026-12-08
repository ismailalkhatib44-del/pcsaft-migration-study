# PCSAFT

Self-contained Julia implementation of the non-associating PC-SAFT equation
of Gross and Sadowski (2001), for one or two components. Only Julia standard
libraries are used. All thermodynamic calculations use explicit component
parameters; the implementation contains no compound database or reference-case
recognition.

## Loading and examples

From the project directory, start Julia with `julia --project=.` and run:

    using PCSAFT

    m = [1.0000, 2.0020]
    sigma = [3.7039, 3.6184]
    epsilon = [150.030, 208.110]
    mass = [16.0425, 44.0956]
    kij = zeros(2, 2)
    x = [0.5, 0.5]

    state = evaluate_state(
        423.15, 2.0e6, x, m, sigma, epsilon, mass, kij, "stable")

    pressure = evaluate_pressure(
        423.15, 600.0, x, m, sigma, epsilon, kij)

    bubble = bubble_point(
        200.0, x, m, sigma, epsilon, mass, kij)

Always inspect `converged` before using numerical outputs. For a pure fluid,
pass vectors of length one and a 1-by-1 zero matrix.

The entry file can also be loaded directly:

    include("src/PCSAFT.jl")
    using .PCSAFT

## Inputs and outputs

External units are K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K).
`sigma_A` is in angstrom, `epsilon_K` is epsilon/k in K, and the required
molar-mass input is in g/mol. Segment count and `kij` are dimensionless.

Component vectors must have matching lengths. Compositions must be finite,
nonnegative, and sum to one within 1e-8; rounding error within that tolerance
is normalized. Zero component fractions are allowed. Pure parameters and
molar masses must be positive; segment counts below one are allowed.
`kij` must be finite, symmetric, and have a zero diagonal.

`evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, phase)` returns:

- `rho_mol_m3`, `rho_mass_kg_m3`, `P_Pa`, and total `Z`.
- `Ares_J_mol`, `Hres_J_mol`, and `Sres_J_mol_K`.
- `lnphi`, the natural logarithms of component fugacity coefficients.
- `Sres_PT_J_mol_K`, `Gres_J_mol`, `converged`, and `message`.

`evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)` returns
`P_Pa`, `Z`, `Ares_J_mol`, `converged`, and `message`, with an additional
mechanical-stability flag. Zero density is supported. A negative calculated
pressure at a supplied density is a valid mathematical EOS result; convergence
does not imply thermodynamic stability.

`bubble_point(T, x_liquid, m, sigma, epsilon, mass, kij)` returns
`P_Pa`, normalized `y_vapor`, `rho_liquid_mol_m3`,
`rho_vapor_mol_m3`, `converged`, and `message`.
One-component calls and binary pure-composition endpoints use pure saturation.

Invalid inputs raise errors. Unsuccessful numerical solves return
`converged=false`, NaN numerical outputs, and a diagnostic message.

## Thermodynamic conventions

The reduced residual Helmholtz energy is a = Ares/(RT).
The hard-chain and dispersion terms follow Appendix A, using all seven
polynomial coefficients from Table 1. The coefficient b[1,5], where the first
index denotes the chain-length correction and the second denotes density
power, is -161.82646165 as given in the supplied text table.

The constants are R = 8.31446261815324 J/(mol K) and
N_A = 6.02214076e23 mol^-1. Molecular number density in angstrom^-3 equals
molar density times N_A times 1e-30. The corresponding Boltzmann constant is
R/N_A.

A small internal differentiation type evaluates temperature, density, and
independent-composition derivatives, plus the second density derivative.
Fugacity follows A.32-A.33, with the full derivative of A.4. This includes the
explicit connectivity derivative absent from printed A.35. Dispersion
composition differentiation uses A.10, avoiding the mislabeled left side
of A.38.

The public reference table uses total Z equal to one plus its displayed
compressibility field. This project always returns total Z.

The required `Sres_J_mol_K` matches the public table's fixed-density
ideal-gas reference:

    Hres = R*T*(-T*da/dT + Z - 1)
    Sres = R*(-T*da/dT - a)

The fixed-pressure ideal-gas reference in A.48 is exposed separately:

    Sres_PT = Sres + R*log(Z)
    Gres = Ares + R*T*(Z - 1 - log(Z))

Thus Gres = Hres - T*Sres_PT and Gres/(RT) = sum(x .* lnphi).

## Phase selection and numerical limits

Density searches use packing fraction below pi/(3*sqrt(2)). Pressure extrema
divide the search into branches, and safeguarded iterations refine roots.
A near-critical refinement searches for narrow negative-slope intervals.

`"vapor"` selects the lowest-density mechanically stable root; `"liquid"`
selects the highest. If only one root exists, both select that root.
`"stable"` selects the minimum homogeneous Gibbs energy among these roots.
It does not perform a mixture tangent-plane stability analysis or a flash.

Binary bubble calculations solve equal pressures and component chemical
potentials with transformed variables, damped Newton iterations, numerical
Jacobians, and multiple initial guesses. Final checks require distinct,
mechanically stable phases and the outer vapor/liquid density branches.
Very near criticality, extremely small saturation pressures, or difficult
mixtures may return nonconvergence. The multistart search is not a proof
that every possible coexistence solution has been found.

Association, explicit polar interactions, ideal-gas heat capacities,
parameter fitting, and general multiphase flash calculations are outside scope.

## Validation and submission record

Run the supplied tests without downloading external packages:

    julia --project=. test/runtests.jl

Alternatively, use Julia's standard package test command:

    julia --project=. -e 'using Pkg; Pkg.test()'

The tests include all 20 supplied public rows, pressure round trips,
finite-difference thermodynamic derivatives, component permutation,
dilute limits, fugacity/Gibbs consistency, multiple density roots,
pure and binary coexistence residuals, and invalid inputs.
Reference tolerances accommodate displayed rounding and small constant or
implementation differences. Reference data are used only by tests.

Manifest: `submission.toml`.
Entry file: `src/PCSAFT.jl`.
Final review performed: equation, unit, derivative, interface, and
failure-path reasoning checks against the supplied material.
Compilation and numerical tests were not executed in the tool-free attempt.
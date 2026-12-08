# FrozenPCSAFT

A self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation for pure fluids and binary mixtures. All component parameters are explicit. No external packages, property databases, executables, or network access are used.

Requires Julia 1.9 or later. From this project directory, start `julia --project=.` and load:

    using FrozenPCSAFT

A methane–propane homogeneous state:

    m = [1.0000, 2.0020]
    sigma = [3.7039, 3.6184]
    epsilon = [150.030, 208.110]
    mass = [16.0425, 44.0956]
    kij = zeros(2, 2)
    x = [0.4, 0.6]
    state = evaluate_state(
        423.15, 8.0e6, x, m, sigma, epsilon, mass, kij, "stable")
    state.rho_mol_m3
    state.lnphi

Fixed-density pressure uses the same parameters:

    pressure = evaluate_pressure(
        423.15, 2000.0, x, m, sigma, epsilon, kij)

An isothermal propane–hexane bubble point:

    bubble = bubble_point(
        300.0, [0.5, 0.5], [2.0020, 3.0576], [3.6184, 3.7983],
        [208.110, 236.770], [44.0956, 86.1754], zeros(2, 2))
    bubble.converged
    bubble.P_Pa
    bubble.y_vapor

Check `converged` before using bubble results. A failed bubble search returns NaN properties and an explanatory message. Invalid inputs raise an error. Homogeneous-state density failures raise `ConvergenceError`.

## Units and reference conventions

Inputs use K, Pa, mol/m3, and molar masses in g/mol. Segment diameters `sigma_A` use angstrom; `epsilon_K` is epsilon/k in K. Output energies are J/mol, entropies J/(mol K), and mass densities kg/m3. `Z` is the full compressibility factor, including the ideal contribution.

Constants are R = 8.31446261815324 J/(mol K) and NA = 6.02214076e23 mol^-1. Internal molecular number density is in angstrom^-3, obtained by multiplying mol/m3 by NA × 10^-30.

Mole fractions must be finite, nonnegative, and sum to one within 1e-8; roundoff within that tolerance is normalized. Parameter vectors must have equal length, one or two. Segment numbers, diameters, energies, and masses must be positive. Segment numbers below one are supported. The interaction matrix must be finite, symmetric, and have zero diagonal.

There are two distinct residual entropy conventions in the supplied material. The frozen public values correspond to the ideal gas at the same temperature and density:

    Sres_J_mol_K = R * (-T * dares_dT - ares)

Here ares = Ares/(RT), and the temperature derivative holds density and composition fixed. This field follows that public convention. The paper's same-temperature, same-pressure entropy is also returned:

    Sres_TP_J_mol_K = Sres_J_mol_K + R * log(Z)

Consequently, Gres = Hres - T*Sres_TP. Hres follows paper equation A.46, and Ares follows A.1–A.10. Neither entropy includes ideal-gas heat-capacity or mixing contributions.

## Scientific implementation

The implementation uses the supplied Fortran's full precision dispersion coefficients, Lorentz–Berthelot combining rules, and temperature-dependent segment diameters. It includes the reciprocal correction to equation A.11.

All properties derive from one residual Helmholtz expression. A small internal second-order forward differentiation type supplies density derivatives; the same arithmetic supplies temperature and unconstrained composition derivatives. This includes the explicit derivative of the chain mole-fraction prefactor, which is missing from the printed A.35. It avoids duplicating the legacy derivative expressions and their transcription risks.

The hard-sphere expression is rearranged to remove divisions by density. Horner polynomials and `log1p` retain a regular zero-density limit.

Density selection searches mechanically stable monotone branches below the close-packing bound. Pressure roots use safeguarded Newton iteration with bracketing. Vapor selects the lowest-density available stable root; liquid selects the highest. If only one root exists, both return it. Stable selects the minimum molar Gibbs energy among roots at the requested composition. This is a homogeneous-state selection, not a global mixture phase-stability or flash calculation.

Bubble calculations solve component fugacity equality, normalizing vapor composition at each trial pressure. They bracket pressure on distinct liquid and vapor branches and reject the trivial identical-phase solution. Pure inputs and binary endpoint compositions use pure-fluid saturation. The solver does not claim that every temperature and composition has a bubble point. Critical states with indistinguishable densities, extremely difficult mixtures, or unsuccessful numerical searches are reported as failures. Association, explicit polar terms, solid phases, LLE, and general flash calculations are outside the interface.

## Validation and delivery note

The interoperability manifest is `submission.toml`; its entry file is `src/FrozenPCSAFT.jl`.

Run the included checks with:

    julia --project=. test/runtests.jl

The tests contain all 20 supplied public reference rows, pressure–density round trips, Helmholtz derivative checks, caloric and fugacity identities, component-order invariance, zero-density limits, invalid-input checks, and pure/binary phase-equilibrium consistency checks. Reference rows occur only in tests.

This submission was prepared under the tool-free envelope. No Julia compilation or tests were executed. The self-review performed was reasoning-based: coefficient transcription, unit conversions, zero-density algebra, differentiation rules, phase selection, fugacity normalization, entropy reference conventions, and failure paths were reviewed.

Scientific source: Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887, together with the supplied Gross Fortran source and frozen public reference packet.
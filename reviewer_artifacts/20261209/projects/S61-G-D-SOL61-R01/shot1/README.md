# FrozenPCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one or two explicitly parameterized components. The source uses Base Julia only; the self-tests use the standard-library Test module. No external thermodynamic implementation or runtime reference lookup is used.

The evaluator manifest is `submission.toml`. Its entry file is `src/FrozenPCSAFT.jl`, module `FrozenPCSAFT`.

## Usage

From the project directory, start Julia with `julia --project=.` and use:

    using FrozenPCSAFT

    x = [0.4, 0.6]
    m = [1.2414, 1.0000]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.030; 0.030 0.0]

    state = evaluate_state(
        300.0, 8.0e6, x, m, sigma, epsilon, mass, kij, "stable")
    @assert state.converged
    state.rho_mol_m3
    state.rho_mass_kg_m3
    state.Z
    state.Ares_J_mol
    state.Hres_J_mol
    state.Sres_J_mol_K
    state.Sres_TP_J_mol_K
    state.lnphi

    fixed = evaluate_pressure(
        300.0, state.rho_mol_m3, x, m, sigma, epsilon, kij)
    @assert fixed.converged
    fixed.P_Pa

An isothermal propane–hexane bubble calculation:

    bubble = bubble_point(
        350.0, [0.5, 0.5],
        [2.0020, 3.0576], [3.6184, 3.7983], [208.110, 236.770],
        [44.0956, 86.1754], zeros(2, 2))
    if bubble.converged
        bubble.P_Pa
        bubble.y_vapor
        bubble.rho_liquid_mol_m3
        bubble.rho_vapor_mol_m3
    else
        bubble.message
    end

Pure-fluid inputs use length-one vectors and a 1-by-1 zero interaction matrix. `bubble_point` also supports pure fluids and binary compositions with one exactly zero mole fraction.

## Interfaces and units

Argument order follows the frozen contract:

- `evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)`
- `evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`
- `bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)`

Temperatures are K, pressures Pa, molar densities mol/m3, mass densities kg/m3, residual molar energies J/mol, and residual molar entropy J/(mol K). Segment diameters are supplied in angstrom and molar masses in g/mol. `epsilon_K` is epsilon divided by Boltzmann's constant, in K.

All component vectors have identical ordering. Compositions must be finite, nonnegative, and sum to one within 1e-10; accepted rounding error is normalized. Segment numbers, diameters, energies, and supplied molar masses must be finite and positive. Segment numbers below one are supported. Interaction matrices must be finite, symmetric, and have zero diagonal, with 1e-12 tolerance for rounding.

Constants:

- R = 8.31446261815324 J/(mol K).
- Avogadro constant = 6.02214076e23 mol^-1.
- Molecular number density in angstrom^-3 is molar density times Avogadro's constant times 1e-30.
- Boltzmann's constant, if expressed independently, is R divided by Avogadro's constant.
- The admissible packing fraction is below pi/(3 sqrt(2)); the numerical bound is that value multiplied by (1 - 1e-9).

`evaluate_state` returns all required state fields, `lnphi`, and `converged`. Fugacity coefficients can be obtained as `exp.(state.lnphi)`. It additionally returns entropy with the pressure reference, residual Gibbs energy, mass density, packing fraction, calculated pressure, and pressure residual.

`evaluate_pressure` accepts zero density and returns P=0, Z=1, and Ares=0. It additionally returns the pressure derivative with respect to molar density and a mechanical-stability flag. Fixed-density evaluation can return negative EOS pressure or a negative pressure derivative; successful evaluation does not assert phase stability.

Invalid inputs raise an ArgumentError or DomainError. Failed state or bubble iterations return `converged=false`, NaN result fields, and an explanatory message. Extreme parameter combinations outside representable Float64 arithmetic raise a clear numerical-range error.

## Thermodynamic conventions and entropy repair

The implementation follows Gross and Sadowski, Ind. Eng. Chem. Res. 2001, 40, 1244–1260, DOI 10.1021/ie0003887, and the supplied Gross Fortran property routines.

The dimensionless residual Helmholtz energy is a = Ares/(N k T). Its molar value is R T a. Temperature and composition derivatives hold molecular density fixed. Composition derivatives independently vary each mole fraction without imposing the normalization constraint during differentiation.

Properties are obtained from the same Helmholtz expression:

    Z = 1 + eta * da/deta
    lnphi_k = a + Z - 1 + da/dx_k - sum(x_j * da/dx_j) - log(Z)
    Ares = R*T*a
    Hres = R*T * (-T*da/dT + Z - 1)
    Sres = R * (-T*da/dT - a)
    Sres_TP = Sres + R*log(Z)
    Gres = R*T * (a + Z - 1 - log(Z))

`Sres_J_mol_K` uses the ideal-gas reference at the same temperature, density, and composition, matching the supplied public entropy convention. It is the negative temperature derivative of molar Ares at fixed density and composition. `Sres_TP_J_mol_K` uses the ideal-gas reference at the same temperature, pressure, and composition, as in Eqs. A.47–A.48 and the supplied Fortran H_EOS output.

The disclosed entropy failures identify a reference-state mismatch: the previous field returned the pressure-reference entropy, whereas the public values correspond to the density-reference entropy. Their difference is the general conversion R*log(Z) in Eq. A.47. The repair removes this conversion from the required entropy field and exposes the pressure-reference result separately. It changes no EOS coefficients, derivatives, density roots, enthalpy, fugacity, or equilibrium calculations and uses no case-dependent adjustments.

Hres and Gres use the ideal-gas reference at the same temperature and pressure. Ares and the required Sres use the reference at the same temperature and density. Consequently the consistent identities are:

    Hres - T*Sres_TP = Gres
    Hres - T*Sres = Ares + R*T*(Z - 1)

Ideal-gas caloric contributions are not included.

The full-precision Fortran dispersion constants are retained, including its row multipliers for b coefficients. C1 is the reciprocal compressibility expression, correcting the documented misprint in printed Eq. A.11. Differentiating the complete hard-chain energy includes the explicit chain-weight term missing from printed Eq. A.35.

Caloric values are returned explicitly, avoiding the uninitialized wrapper outputs in the supplied program. The legacy TEST early return, COMMON blocks, implicit typing, and unbounded outer equilibrium loop are not retained.

## Density and equilibrium calculations

Density calculations bracket monotonic pressure branches using the pressure derivative, including local extrema refinement to detect narrow near-critical slope changes. Root refinement combines Newton steps with bisection safeguards.

`"vapor"` selects the lowest-density admissible mechanically stable root; `"liquid"` selects the highest-density root. If there is one root, both selectors return it. `"stable"` selects minimum Gibbs energy among mechanically stable homogeneous roots at the supplied composition. It does not perform composition stability analysis or a mixture flash.

Binary bubble calculations solve both component fugacity equalities using logarithmic pressure and a vapor-composition logit. Initial estimates come from calculated pure-fluid saturation, a same-composition Gibbs crossing, and parameter-scaled pressure searches. The vapor follows the pressure branch connected to zero density and the liquid follows the highest-density branch. Newton iteration uses a finite-difference equilibrium Jacobian, line search, and a successive-substitution fallback.

A successful bubble result requires component log-fugacity residuals below 3e-8 and a liquid molar density greater than the vapor density by a logarithmic separation exceeding 1e-6. Unresolved critical limits, identical homogeneous solutions, and unsuccessful searches report failure. The bubble solver is not a general LLE or flash solver.

## Validation and execution status

Run the supplied checks with:

    julia --project=. test/runtests.jl

Alternatively use the standard package test command:

    julia --project=. -e 'using Pkg; Pkg.test()'

Checks cover all 20 frozen public states, including asserted entropy comparisons, pressure–density round trips, independent finite-difference thermodynamic derivatives, component-mole chemical potentials at fixed volume, component permutation, zero-fraction endpoints, ideal limits, input rejection, pure-fluid saturation, and binary bubble fugacity equality. Entropy checks verify the fixed-density derivative of molar Ares and both reference-state identities.

The public reference field called “Compressibility factor” displays Z-1; tests compare against the supplied derived Z. The supplied nitrogen fixture is used rather than the paper's different nitrogen parameters. Reference values are confined to test files and never select implementation behavior.

The repair was reviewed algebraically using the supplied paper, public rows, and disclosed failure report. No tools, compilation, or numerical execution were available during this attempt. The manifest is `submission.toml`, the entry file is `src/FrozenPCSAFT.jl`, and the updated self-checks are included for execution after freezing; they are not claimed to have passed.
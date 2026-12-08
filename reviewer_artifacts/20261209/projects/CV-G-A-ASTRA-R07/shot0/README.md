# GrossPCSAFT

A self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT model for one or two components. Only Julia standard libraries are used. Component names and reference cases are not used by the implementation.

## Usage

From this project directory:

    julia --project=.

Then:

    using GrossPCSAFT

    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    s = evaluate_state(298.15, 2.0e6, [0.5, 0.5],
                       m, sigma, epsilon, mass, kij, "stable")
    fugacity_coefficients = exp.(s.lnphi)

    p = evaluate_pressure(298.15, s.rho_mol_m3, [0.5, 0.5],
                          m, sigma, epsilon, kij)

    b = bubble_point(110.0, [0.2, 0.8],
                     m, sigma, epsilon, mass, kij)

Alternatively, include `src/GrossPCSAFT.jl` and use `.GrossPCSAFT`.

## Inputs and conventions

External units are K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K). Segment diameter is supplied in angstrom, energy as epsilon/k in K, and molar mass in g/mol. Segment numbers and binary interaction parameters are dimensionless.

Constants are R = 8.31446261815324 J/(mol K) and Avogadro's constant = 6.02214076e23 mol^-1. Internally, molecular number density is in angstrom^-3; one cubic angstrom is 1e-30 m3.

Compositions must be nonnegative and sum to one within 1e-10. Only this small rounding discrepancy is normalized. Parameters must have matching dimensions. Segment numbers, diameters, and molar masses must be positive; energy parameters may also be zero. The interaction matrix must be finite, symmetric, and have a zero diagonal.

`Z` is the total compressibility factor, including 1. The supplied public table's displayed compressibility field is Z minus 1.

`Ares_J_mol` is residual Helmholtz energy relative to an ideal gas at the same temperature, density, and composition. `Hres_J_mol` is residual enthalpy.

The supplied public entropy rows use the same-density ideal-gas reference. Consequently:

- `Sres_J_mol_K = (Ures - Ares)/T` reproduces that convention.
- `Sres_TP_J_mol_K = Sres_J_mol_K + R*log(Z)` supplies the same-pressure convention of paper equation A.48.
- `Gres_J_mol = Hres_J_mol - T*Sres_TP_J_mol_K`.

This distinction matters: the public entropy values and the paper's same-pressure entropy are different quantities.

Logarithmic fugacity coefficients are returned as `lnphi`, avoiding unnecessary exponential overflow. Obtain phi with `exp.(result.lnphi)`.

## Density and equilibrium calculations

Density solutions are bracketed on increasing-pressure intervals separated by numerically located spinodals. `"vapor"` selects the lowest-density mechanically stable root; `"liquid"` selects the highest. If only one such root exists, both select it. `"stable"` minimizes homogeneous Gibbs energy over these roots at the specified composition. This is not a mixture flash or a global compositional stability calculation.

The bubble solver simultaneously satisfies pressure equality and both component chemical-potential equalities. It uses transformed density/composition variables, damped Newton steps, and several parameter-derived initial guesses. Both final phases must have positive pressure, positive pressure slopes, and distinct densities. Binary endpoints use pure-fluid saturation.

All searches have finite iteration limits. Unsuccessful bubble calculations return `converged=false`, NaN pressure/densities, and a message. Invalid inputs and unsuccessful density calculations raise clear errors. Exact critical points, exceptionally narrow spinodal intervals, and phase density ratios below 1.00001 are not resolved as distinct bubble phases.

Fixed-density calculations may legitimately return negative pressure in an unstable or stretched-fluid region; this is an EOS evaluation, not a claim of equilibrium stability. Packing fractions at or above the close-packing limit are rejected.

## Scientific implementation

The implementation follows the supplied Gross and Sadowski paper, *Industrial & Engineering Chemistry Research* 40 (2001), 1244–1260, especially Appendix A, and the full-precision dispersion coefficients in the supplied `PERTPAR` routine.

The hard-sphere, chain, and dispersion Helmholtz contributions share one analytic kernel. Pressure uses the corresponding analytic density derivative. Temperature and unconstrained composition derivatives use complex-step differentiation of that kernel; this introduces no subtractive finite-difference cancellation. The bubble solver's small numerical Jacobian is separate from these thermodynamic derivatives.

The migration includes the source's correction to A.11: the entire compressibility bracket is inverted. Differentiating the complete chain Helmholtz contribution also includes the explicit component-weight derivative omitted from the printed A.35. Polynomial derivatives avoid negative powers at zero density, and moment ratios plus `log1p` provide finite dilute limits.

The legacy COMMON blocks, fixed array storage, uninitialized caloric outputs, and unbounded outer iteration are replaced by explicit arguments, local data, returned properties, and bounded solvers. No association, polar, ideal-gas heat-capacity, or parameter-fitting model is implied.

## Checks and delivery

Run the included checks with:

    julia --project=. -e 'using Pkg; Pkg.test()'

They cover all 20 supplied public homogeneous states, six fugacity references, nine bubble references, thermodynamic identities, density derivatives, component permutation, the dilute limit, and invalid inputs. Reference values occur only in tests.

The manifest is `submission.toml`; its entry file is `src/GrossPCSAFT.jl`. A reasoning-based review checked equations, dimensions, composition derivatives, root selection, entropy reference conventions, and convergence handling. No compiler or tests were executed during this frozen tool-free attempt.
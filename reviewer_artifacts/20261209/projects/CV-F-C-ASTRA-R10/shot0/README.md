# PCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one or two components, using explicit parameters and Julia standard libraries.

The interoperability manifest is `submission.toml`; the entry file is `src/PCSAFT.jl`, defining module `PCSAFT`.

## Usage

Start Julia with `julia --project=.` and load the package:

    using PCSAFT

    T = 298.15
    P = 8.0e6
    x = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.030; 0.030 0.0]

    state = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
    @assert state.converged
    state.rho_mol_m3
    state.lnphi

    pressure = evaluate_pressure(
        T, state.rho_mol_m3, x, m, sigma, epsilon, kij)

Binary bubble-point example:

    bubble = bubble_point(
        330.0, [0.5, 0.5],
        [2.0020, 3.0576], [3.6184, 3.7983], [208.110, 236.770],
        [44.0956, 86.1754], zeros(2, 2))
    bubble.converged

The source can alternatively be loaded with `include("src/PCSAFT.jl")` followed by `using .PCSAFT`.

## Units and conventions

Inputs use K, Pa, and mol/m3. Segment diameters are in angstrom, epsilon/k in K, and the explicitly named molar-mass argument in g/mol. Outputs use mol/m3, kg/m3, J/mol, and J/(mol K).

Constants are R = 8.31446261815324 J/(mol K) and Avogadro's constant = 6.02214076e23 mol^-1. Internal molecular number density in angstrom^-3 equals molar density multiplied by Avogadro's constant and 10^-30.

`Z` is the complete compressibility factor, including the ideal contribution of one. Fugacity coefficients are returned as their natural logarithms, `lnphi`.

For dimensionless residual Helmholtz energy a = Ares/(RT), with a_T evaluated at fixed molar density and composition:

- Ares = RT a.
- Hres = RT[-T a_T + Z - 1].
- `Sres_J_mol_K` = R[-T a_T - a].
- `Sres_TP_J_mol_K` = `Sres_J_mol_K` + R log(Z).
- Gres = RT[a + Z - 1 - log(Z)].

The required entropy field follows the supplied public reference rows: the ideal-gas reference is at the same temperature and density. The additional `Sres_TP_J_mol_K` field uses the same temperature and pressure, as in Gross equation A.48. Consequently, Gres = Hres - T*Sres_TP.

Composition must be nonnegative and sum to one within 10^-8; only this rounding discrepancy is normalized. Parameters must be finite and positive. Symmetric finite interaction matrices with zero diagonal are required. Inputs are copied and are not modified.

## Scientific implementation

The model implements Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887, especially Table 1 and Appendix A. It includes the temperature-dependent segment diameter, hard-chain reference, second-order dispersion, and Lorentz–Berthelot combining rules.

Pressure is an analytic density derivative of the residual Helmholtz energy. Temperature and independent-composition derivatives use complex-step differentiation of the same analytic energy expression. The chemical-potential projection includes derivatives of the explicit chain weights as well as moment and dispersion terms. Density-independent moment ratios make the Helmholtz expression regular at zero density.

Density inversion identifies pressure extrema and brackets roots on the resulting monotone intervals. A local minimization of the pressure slope helps resolve narrow near-critical loops. Positive-slope roots are retained:

- `"vapor"` selects the lowest density.
- `"liquid"` selects the highest density.
- `"stable"` selects the lowest homogeneous Gibbs energy at the supplied composition.

When only one root exists, all three selections return that root. Stable selection compares homogeneous density roots; it is not a mixture stability analysis or a multiphase flash.

Bubble calculations enforce equal pressure and both chemical potentials using damped Newton iterations with multiple initial guesses. Pure saturation calculations provide initial guesses when possible. Returned solutions must have distinct liquid and vapor densities, positive pressure slopes, matching pressures, and matching component fugacities. Exact pure composition endpoints use pure saturation.

The supported packing fraction is 0 through 0.7404. Fixed-density evaluations can represent unstable or negative-pressure homogeneous states; `mechanically_stable` distinguishes these from stable branches. Successful evaluation alone does not imply equilibrium stability.

Malformed inputs raise `ArgumentError`. Unresolved state inversions or bubble calculations return `converged=false` and a diagnostic message. Always inspect this flag. Bubble convergence is not guaranteed near criticality, for extremely small vapor fractions, or for parameters with complicated phase topology. Association, polar terms, solid phases, and global liquid-liquid stability analysis are outside scope.

## Validation and delivery status

Run the included self-tests with:

    julia --project=. test/runtests.jl

The tests cover all 20 supplied public rows, pressure inversion, Helmholtz density and temperature identities, fugacity/Gibbs consistency, component-order invariance, identical-component reduction, the vacuum limit, input rejection, and binary coexistence conditions. Public values occur only in the test file; the implementation has no case-specific lookup logic.

Reasoning-based review checked coefficient transcription, SI conversion, the zero-density limit, density derivatives, independent-composition chemical potentials, temperature dependence, entropy-reference conventions, root selection, and rejection of trivial bubble solutions. The project and tests were not compiled or executed during the frozen tool-free attempt.
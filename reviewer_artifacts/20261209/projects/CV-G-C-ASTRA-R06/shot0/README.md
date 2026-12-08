# PCSAFT

A self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation for one or two components. It uses explicit parameters and Julia standard libraries only. Association, polar contributions, and ideal-gas caloric models are outside scope.

Requires Julia 1.9 or later. From this directory, start `julia --project=.` and load `using PCSAFT`. No external package installation or parameter database is required.

## Usage

The argument order is fixed by `submission.toml`.

    using PCSAFT

    x = [0.5, 0.5]
    m = [1.2414, 1.0000]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.030; 0.030 0.0]

    state = evaluate_state(
        298.15, 8.0e6, x, m, sigma, epsilon, mass, kij, "stable")

    pressure = evaluate_pressure(
        298.15, state.rho_mol_m3, x, m, sigma, epsilon, kij)

A binary methane/propane bubble-point example:

    bubble = bubble_point(
        200.0, [0.3, 0.7],
        [1.0000, 2.0020],
        [3.7039, 3.6184],
        [150.030, 208.110],
        [16.0425, 44.0956],
        zeros(2, 2))

Always inspect `converged`. Invalid inputs raise descriptive errors; unsuccessful equilibrium calculations return `converged=false` with NaN result fields and a message.

Temperatures are K, pressures Pa, molar densities mol/m³, mass densities kg/m³, energies J/mol, and entropies J/(mol K). Input molar masses are g/mol, as required by the interface. Segment diameters `sigma_A` are angstrom, and energy parameters `epsilon_K` are epsilon/k in K. Segment numbers may be nonintegral.

Mole fractions must be finite, nonnegative, and sum to one within 1e-8. Only rounding-sized normalization is performed. Interaction matrices must be symmetric with zero diagonal within 1e-12. Inputs are copied rather than modified.

## Thermodynamic conventions

`Z` is the total compressibility factor, not Z−1. `Ares_J_mol` is residual molar Helmholtz energy relative to the ideal gas at the same temperature and density. `Hres_J_mol` is residual molar enthalpy.

The supplied public entropy values use the same-temperature, same-density reference:

    Sres(T,rho) = -R * (a + T * da/dT)
    a = Ares/(R*T)

Consequently, `Sres_J_mol_K` and its explicit alias `Sres_TV_J_mol_K` use that convention. For example, the public methane row at 298.15 K and 100 bar gives approximately −2.7223 J/(mol K) in this convention.

The additional output `Sres_TP_J_mol_K` implements the same-temperature, same-pressure reference in paper Eq. A.48:

    Sres(T,P) = Sres(T,rho) + R*log(Z)

Use this latter field in `Gres = Hres - T*Sres(T,P)`. The module also returns `Gres_J_mol`, `Ures_J_mol`, and dimensionless `lnphi`. Fugacity is `x[i] * exp(lnphi[i]) * P`.

Constants are R = 8.31446261815324 J/(mol K) and N_A = 6.02214076e23 mol⁻¹. An angstrom is exactly 1e-10 m. Internally, molecular number density is in angstrom⁻³; all exposed densities are converted to SI.

## Equations and numerical behavior

The implementation follows Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887, principally Appendix A, and the supplied Gross Fortran source.

A single residual Helmholtz expression defines all properties. A small internal second-order forward derivative type supplies density, temperature, and independent composition derivatives without external automatic-differentiation packages. Temperature derivatives hold molecular density fixed. Composition derivatives include the direct chain-connectivity term.

The implementation retains the Fortran dispersion constants at their supplied precision, applies the second-order polynomial row multipliers once, and uses the corrected reciprocal in Eq. A.11. Density-independent moment ratios and `log1p` remove the removable zero-density singularities. Zero fixed density returns exactly P = 0, Z = 1, and Ares = 0.

Density solving first locates spinodals on combined logarithmic and linear packing-fraction grids, then brackets pressure roots between extrema. Safeguarded Newton refinement and an explicit pressure-closure check determine accepted roots. Only roots with positive pressure derivative are eligible:

- `"vapor"` selects the lowest eligible density.
- `"liquid"` selects the highest eligible density.
- `"stable"` selects the smallest Gibbs energy among eligible homogeneous roots.

When there is only one root, all three selections return it. “Stable” describes homogeneous-root selection at the specified composition; it is not a global composition-stability or flash calculation.

Bubble points solve component fugacity equality using logarithmic pressure and composition variables. Initial estimates come from EOS saturation calculations and liquid chemical potentials. A simultaneous liquid-density, vapor-density, and composition solver provides a fallback. Returned results require distinct mechanically stable branches and verified pressure/fugacity closure. Pure-fluid calls and binary endpoints are supported.

Packing fractions at or above pi/(3sqrt(2)) are excluded. Finite root scans cannot guarantee detection of arbitrarily narrow near-critical branches. Coalescing phases, extreme underflow-scale vapor pressures, or difficult multiple-coexistence cases can therefore return unsuccessful calculations. No global tangent-plane stability test or uniqueness claim is made for bubble points.

## Checks and delivery

Run the included checks with:

    julia --project=. test/runtests.jl

The checks cover all 20 supplied rounded public reference states, pressure inversion, the zero-density limit, component-order invariance, input rejection, independent finite-difference thermodynamic identities, fugacity/Gibbs consistency, pure saturation, and binary coexistence closure. Public rows occur only in the test file and are never consulted by the implementation.

The frozen tool-free envelope prohibited execution. These checks are supplied for the runner and have not been claimed as executed. The reasoning-based review checked derivative propagation, density/unit conversions, entropy reference conventions, polynomial indexing, reciprocal C1, pure and zero-composition limits, pressure bracketing, nontrivial phase separation, and failure reporting.

Delivery manifest: `submission.toml`. Entry file: `src/PCSAFT.jl`. The implementation is a fresh Julia formulation of the supplied equations; the legacy standalone control flow, COMMON storage, and uninitialized caloric-output transfer are not retained.
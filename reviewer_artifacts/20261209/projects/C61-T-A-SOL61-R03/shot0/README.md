# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for pure fluids and binary mixtures. It implements the Gross–Sadowski hard-chain and dispersion terms using explicit component parameters. Only Julia standard libraries are required; no database, network access, or external thermodynamic implementation is used.

Requires Julia 1.8 or later. From the project directory, run:

    julia --project=. examples/titan.jl
    julia --project=. test/runtests.jl

The evaluator interface is declared in `submission.toml`; its entry file is `src/TitanPCSAFT.jl` and its module is `TitanPCSAFT`.

## Usage

    using TitanPCSAFT

    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma_A = [3.2992, 3.7039]
    epsilon_K = [89.223, 150.030]
    mass_g_mol = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    state = evaluate_state(
        110.0, 500000.0, x, m, sigma_A, epsilon_K,
        mass_g_mol, kij, "liquid"
    )

    pressure = evaluate_pressure(
        110.0, state.rho_mol_m3, x, m, sigma_A, epsilon_K, kij
    )

    bubble = bubble_point(
        110.0, x, m, sigma_A, epsilon_K, mass_g_mol, kij
    )

Pure-fluid calls use vectors of length one and a 1×1 zero interaction matrix. Binary bubble calls require two entries; a zero liquid mole fraction reduces the calculation to pure-component saturation of the present component.

Every interface returns a named tuple containing `converged`. Successful calculations return `true`. Invalid inputs raise `ArgumentError`; unresolved roots or coexistence raise `ConvergenceError`; densities outside the physical packing domain raise `DomainError`. Calculations do not modify input arrays.

## Units and residual conventions

External temperature, pressure, molar density, mass density, energy, and entropy use K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). Segment diameters are supplied in angstrom, segment energies as epsilon/k in K, and molecular weights in g/mol.

Constants are `R = 8.31446261815324 J/(mol K)` and `NA = 6.02214076e23 mol⁻¹`. Internal molecular number density in Å⁻³ is molar density multiplied by `NA × 10⁻³⁰`. The corresponding Boltzmann constant is `R/NA`. Mass-density conversion uses the mole-fraction-weighted molecular weight.

Writing `a = Ares/(RT)`, temperature derivatives are taken at fixed molar density, composition, and supplied interaction matrix:

- `Ares_J_mol = RT a`.
- `Hres_J_mol = RT [Z − 1 − T ∂a/∂T]`.
- `Sres_J_mol_K = −R [a + T ∂a/∂T]`.
- `Sres_PT_J_mol_K = Sres_J_mol_K + R ln(Z)`.
- `Gres_PT_J_mol = RT [a + Z − 1 − ln(Z)]`.

The required `Sres_J_mol_K` field uses an ideal-gas reference at the same temperature and density. This matches the supplied public entropy rows. The additional `Sres_PT_J_mol_K` field uses the same temperature and pressure, corresponding to Gross–Sadowski Eq. A.48. Consequently, `Hres − T Sres_PT = Gres_PT`.

`Z` includes the ideal-gas contribution and approaches one at zero density. Returned `lnphi` values are natural logarithms of component fugacity coefficients; component fugacity is `x[i] * P * exp(lnphi[i])`.

## Numerical and scientific behavior

The implementation follows Gross and Sadowski, *Industrial & Engineering Chemistry Research* 40 (2001), 1244–1260, Table 1 and Appendix A, and the supplied Titan implementation by Daniel Cordier. The mixing rules are the arithmetic segment diameter and `sqrt(epsilon_i epsilon_j) (1 − kij)` segment energy.

Directional dual arithmetic differentiates the Helmholtz expression with respect to temperature and independent mole fractions. Composition derivatives hold total molecular density fixed and are projected according to Eq. A.33. Differentiating the complete chain expression includes the explicit logarithmic chain term omitted from the printed Eq. A.35. The contact expression uses the squared denominator in Appendix Eq. A.7.

A factored hard-sphere expression and `log1p` preserve the dilute limit. Pressure uses the analytic density derivative equations. Density searches bracket pressure roots and insert resolved stationary points of the pressure curve. Mechanically unstable roots are discarded. `"vapor"` selects the lowest remaining density, `"liquid"` the highest, and `"stable"` the root with the lowest homogeneous Gibbs energy at the supplied composition. A single root is usable for all three requests.

The stable homogeneous calculation does not perform a mixture flash or a global phase-stability analysis. The density search ends just below the closest-packing fraction `π/(3√2)`; an unresolved root is reported as a failure.

Bubble calculations solve pressure and component chemical-potential equality using bounded steps, line searches, multiple thermodynamic initial estimates, and a pressure-based fallback. Acceptance requires positive pressure, distinct densities, positive pressure derivatives in both phases, and verified fugacity equality. Critical, supercritical, or numerically unresolved coexistence produces a clear failure.

Parameters must be finite, segment numbers and diameters positive, energies nonnegative, and molecular weights positive. Compositions must be nonnegative and sum to one within `1e-10`; only this rounding-sized discrepancy is normalized. Interaction matrices must be symmetric with zero diagonal. A supplied `kij` is held constant during temperature differentiation. Association, explicit polar contributions, solid heat capacities, and the legacy empirical ideal-gas heat-capacity adjustments are outside this project's scope.

## Self-review and validation files

Reasoning-based self-review checked the equations, polynomial indexing, unit conversions, chain composition derivative, fixed-density temperature derivative, entropy reference, Gibbs/fugacity identities, solver failure paths, and component-order symmetry.

`test/runtests.jl` contains all 20 supplied density/Z/caloric examples, six fugacity examples, nine binary bubble examples, thermodynamic derivative checks, dilute limits, ordering checks, and invalid-input checks. Reference values appear only in tests.

The frozen tool-free attempt provided no compiler or execution access. These tests were supplied but were not executed before submission; no runtime validation is claimed.
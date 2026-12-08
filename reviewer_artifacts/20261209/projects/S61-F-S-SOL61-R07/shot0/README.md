# FrozenPCSAFT

A parameterized Julia implementation of non-associating PC-SAFT for one or two components, using Gross and Sadowski (2001), Table 1 and Appendix A. It requires no external packages, services, executables, or component database.

The discovery manifest is `submission.toml`; its entry file is `src/FrozenPCSAFT.jl` and its module is `FrozenPCSAFT`.

## Usage

Start Julia with this project and load the package:

    using FrozenPCSAFT

    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    mass = [16.0425]
    kij = zeros(1, 1)

    state = evaluate_state(298.15, 1e6, [1.0], m, sigma, epsilon,
                           mass, kij, "stable")
    pressure = evaluate_pressure(298.15, state.rho_mol_m3, [1.0],
                                 m, sigma, epsilon, kij)

A binary bubble calculation:

    m = [2.0020, 3.0576]
    sigma = [3.6184, 3.7983]
    epsilon = [208.11, 236.77]
    mass = [44.0956, 86.1754]
    kij = [0.0 0.0; 0.0 0.0]

    bubble = bubble_point(300.0, [0.5, 0.5], m, sigma, epsilon,
                          mass, kij)

Always inspect `converged` before consuming results. Invalid inputs raise `ArgumentError`. Numerical failures return `converged=false`; state and bubble failures include NaN outputs and an explanatory message.

## Units and conventions

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). Input `sigma_A` is in angstrom, `epsilon_K` is epsilon divided by Boltzmann's constant in K, and molar mass is in g/mol. Parameters and composition must share component order. Compositions must sum to one, within a rounding tolerance of 1e-8. Interaction matrices must be finite, symmetric, and have zero diagonal.

The gas constant is exactly the requested `R = 8.31446261815324`. Avogadro's constant is `6.02214076e23 mol⁻¹`; the implied Boltzmann constant is `R / AVOGADRO`. Internally, molecular number density is in Å⁻³. The packing limit is π/(3√2), approached with a numerical margin of 1e-8.

`Z` includes the ideal contribution, so its dilute limit is one. `Ares_J_mol` is the residual Helmholtz energy at the returned temperature and density. `Hres_J_mol` is the residual enthalpy.

The supplied public entropy values use an ideal gas at the same temperature and density: for example, the dense methane row satisfies
`Hres = Ares + T*Sres + R*T*(Z-1)`.
Accordingly, required output `Sres_J_mol_K` uses this volume-based reference. Additional output `Sres_PT_J_mol_K` uses an ideal gas at the same temperature and pressure, as in paper equation A.48:

    Sres_PT = Sres + R*log(Z)

`Gres_J_mol` and `lnphi` use the same-temperature-and-pressure reference. Pure-fluid `lnphi` equals `Gres/(R*T)`. All composition derivatives used for chemical potentials are unconstrained partial derivatives, followed by the mole-fraction weighted subtraction in A.33.

## Numerical behavior

The implementation evaluates hard-chain and dispersion energies and compressibility contributions directly. First-order forward differentiation of the same equations supplies temperature and composition derivatives and mechanical slopes. The hard-sphere expression is rearranged using density-independent moment ratios, avoiding removable zero-density singularities. Fixed-density evaluation therefore also supports zero density exactly.

Pressure inversion locates spinodals, refines extrema of the pressure derivative, and brackets roots on increasing-pressure intervals. `"vapor"` selects the lowest-density mechanically stable root; `"liquid"` selects the highest. If only one root exists, either selects that root. `"stable"` selects minimum Gibbs energy among homogeneous roots at the specified composition. This is density-root selection, not a mixture flash or a global tangent-plane stability analysis.

Bubble calculations enforce equality of both component fugacities, with normalized vapor composition and separately resolved pressure roots. EOS-derived saturation estimates initialize a damped Newton solve with multiple starting points. Pure composition endpoints use the active component's saturation calculation. Trivial solutions with nearly identical phase densities are excluded. Calculations very close to criticality, below representable pressure resolution, outside the packing domain, or without a resolved distinct vapor-liquid solution can return failure. Bubble convergence establishes coexistence and mechanical stability, not a global stability proof against additional phases.

## Checks and finalization

Run the included tests with:

    julia --project=. -e 'using Pkg; Pkg.test()'

Tests cover all 20 supplied public states, pressure round trips, the zero-density limit, a Helmholtz density-derivative identity, a caloric derivative identity, mixture permutation invariance, invalid inputs, pure saturation, and binary fugacity equality.

The frozen tool-free attempt did not execute Julia or these tests. A reasoning-based self-review checked coefficient transcription, SI conversion, residual versus total compressibility, the public entropy reference, unconstrained composition derivatives, pressure-root selection, and exclusion of trivial bubble solutions. The complete manifest, source, documentation, and executable self-checks are included.
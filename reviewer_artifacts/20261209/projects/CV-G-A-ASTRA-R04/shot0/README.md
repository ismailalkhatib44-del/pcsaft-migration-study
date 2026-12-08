# GrossPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for one or two components, based on the supplied Gross Fortran routines and Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887.

The implementation accepts explicit parameters. It contains no compound-name database, external dependencies, or runtime reference-table lookup. Association and explicit polar contributions are outside scope.

## Loading and use

Use Julia 1.9 or later from this project directory:

    julia --project=.

Then:

    using GrossPCSAFT
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    masses = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.5, 0.5]

    s = evaluate_state(298.15, 2e6, x, m, sigma, epsilon, masses, kij, "stable")
    q = evaluate_pressure(298.15, s.rho_mol_m3, x, m, sigma, epsilon, kij)
    b = bubble_point(110.0, x, m, sigma, epsilon, masses, kij)

Check `converged` before using a result. Numerical failures return `converged=false`; invalid inputs raise an explanatory exception. Failure-state numerical fields are NaN.

The manifest also supports direct loading:

    include("src/GrossPCSAFT.jl")
    using .GrossPCSAFT

## Units and reference states

Inputs use kelvin, pascal, mol/m3, segment count, epsilon/k in kelvin, and molar mass in g/mol. Segment diameter `sigma_A` is in angstrom. Returned mass density is kg/m3; energies are J/mol and entropies J/(mol K). Compositions must be nonnegative and sum to one; only roundoff-sized normalization errors are corrected.

Constants are R = 8.31446261815324 J/(mol K) and NA = 6.02214076e23 mol^-1. Internally, molecular number density in angstrom^-3 equals molar density times NA times 1e-30.

`Z` is the full compressibility factor, including the ideal-gas value of one. The supplied public display column instead reports Z minus one.

`Ares_J_mol` is residual Helmholtz energy relative to an ideal gas at the same temperature and density.

`Hres_J_mol` is the enthalpy departure, computed as RT[-T da/dT + Z - 1], where a = Ares/(RT) and the derivative holds molar density and composition fixed.

The supplied public entropy rows use the same-density reference:

    Sres_J_mol_K = R[-T da/dT - a]

Gross and Sadowski Eq. A.48 instead uses the same-pressure reference. It is provided separately:

    Sres_TP_J_mol_K = Sres_J_mol_K + R log(Z)

Consequently, `Gres_J_mol = Hres_J_mol - T*Sres_TP_J_mol_K`. The implementation also returns both `lnphi` and `phi`.

## Numerical method and migration decisions

The residual Helmholtz energy contains the hard-sphere, chain, and first- and second-order dispersion contributions. Lorentz-Berthelot mixing uses arithmetic segment diameters and geometric segment energies multiplied by 1-kij. The higher precision dispersion constants come from the supplied PERTPAR routine.

The missing reciprocal in printed Eq. A.11 is corrected, as explicitly documented in the Fortran source. The explicit composition dependence of the chain term is retained when differentiating Eq. A.4, including the derivative of its mole-fraction prefactor.

Pressure is evaluated analytically from the Helmholtz model. Composition and temperature derivatives use complex-step differentiation of that same model. Composition derivatives are unconstrained, and temperature derivatives hold physical molar density fixed. Algebraic rearrangement and `log1p` make zero and dilute densities evaluable without division by packing fraction.

Density roots are isolated on mechanically stable intervals using a uniform and logarithmic scan for pressure extrema followed by safeguarded Newton iteration. `"vapor"` selects the lowest density root and `"liquid"` the highest. When only one root exists, both select it. `"stable"` chooses the minimum homogeneous Gibbs energy among resolved mechanically stable roots at the supplied composition. This is not a global mixture flash or tangent-plane stability calculation.

Bubble calculations solve normalized vapor composition and then equality of component fugacities as a scalar pressure problem. Pressure and composition searches are bounded, and branch loss triggers local refinement. Final results independently re-isolate both phase densities and verify pressure, fugacity equality, and distinct densities. Endpoint liquid compositions are allowed.

As with other finite numerical searches, exceptionally narrow near-critical intervals or extreme parameters may remain unresolved. Such cases return failure rather than a claimed equilibrium. A bubble point need not exist at every valid temperature and composition.

The legacy interactive driver, fixed-size COMMON blocks, inconsistent TEST declarations, and uninitialized wrapper caloric outputs are replaced by explicit functions and local data. Inputs are copied and are not mutated. Molar masses affect mass-density conversion only.

## Validation and finalization note

Manifest: `submission.toml`.
Entry file: `src/GrossPCSAFT.jl`.

Run the included checks with:

    julia --project=. test/runtests.jl

The tests contain all 20 supplied density/caloric rows, six fugacity references, nine bubble references, ideal-gas limits, thermodynamic identities, finite-difference derivative checks, component permutation checks, and invalid-input checks. Reference values occur only in the tests.

A reasoning-based review checked equation transcription, the A.11 reciprocal, polynomial indexing, unit conversions, unconstrained composition derivatives, fixed-density temperature derivatives, entropy conventions, root selection, and failure handling. No tools, Julia execution, compilation, or numerical tests were available during this frozen submission; the included tests have not been run.
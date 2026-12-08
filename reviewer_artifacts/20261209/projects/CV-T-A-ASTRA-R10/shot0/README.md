# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT with explicit component parameters. It requires Julia 1.9 or later and only the LinearAlgebra standard library.

The interoperability manifest is `submission.toml`; the entry file is `src/TitanPCSAFT.jl`, defining module `TitanPCSAFT`.

## Usage

Start Julia with `julia --project=.` and enter:

    using TitanPCSAFT
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.5, 0.5]

    state = evaluate_state(298.15, 2e6, x, m, sigma, epsilon, mass, kij, "stable")
    @assert state.converged
    state.rho_mol_m3, state.Z, state.phi

    pressure = evaluate_pressure(298.15, state.rho_mol_m3, x, m, sigma, epsilon, kij)
    @assert pressure.converged

    bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)
    @assert bubble.converged
    bubble.P_Pa, bubble.y_vapor

For a pure fluid, pass vectors of length one and a 1×1 zero interaction matrix. The binary bubble function also accepts pure endpoints such as `[1.0, 0.0]`.

Inputs are temperature in K, pressure in Pa, molar density in mol/m³, segment diameter in angstrom, segment energy divided by Boltzmann's constant in K, and molar mass in g/mol. Energies are returned in J/mol and entropies in J/(mol K). `rho_kg_m3` is an additional mass-density output.

Compositions must be nonnegative and sum to one within 1e-8; accepted roundoff is normalized on a copy. Parameters and molar masses must be finite and positive. Interaction matrices must be finite, symmetric, and have zero diagonal. Inputs are never modified.

## Thermodynamic conventions

`Z` includes the ideal contribution: it approaches 1 at zero density. The public reference display headed “Compressibility factor” instead contains `Z - 1`.

Writing `a = Ares/(nRT)` and taking temperature derivatives at fixed molar density and composition:

- `Ares_J_mol = RT a`.
- `Hres_J_mol = RT[-T a_T + Z - 1]`.
- `Sres_J_mol_K = -R[a + T a_T]`.
- `Sres_PT_J_mol_K = Sres_J_mol_K + R log(Z)`.
- `Gres_J_mol = RT[a + Z - 1 - log(Z)]`.
- `lnphi_i = mu_i_res/(RT) - log(Z)`.

The required entropy output uses an ideal gas at the same temperature and density. This matches the disclosed public entropy rows. The additional `Sres_PT_J_mol_K` uses an ideal gas at the same temperature and pressure, as in Gross and Sadowski Eq. A.48.

Constants are `R = 8.31446261815324 J/(mol K)`, `N_A = 6.02214076e23 mol⁻¹`, and `1 Å³ = 1e-30 m³`. Pressure consistently uses `rho_mol_m3 * R * T * Z`.

## Numerical behavior

The residual Helmholtz expression follows Gross and Sadowski (2001), Appendix A and Table 1. Unlike-segment energies use `sqrt(epsilon_i * epsilon_j) * (1-kij)`. Both component orders enter the mixture sums.

Temperature and independent composition derivatives use an internal forward-mode differentiation implementation. Differentiating the complete hard-chain Helmholtz expression includes the composition term missing from the printed Eq. A.35 and identified in the supplied Fortran comments.

Density searches locate mechanical spinodals on a combined logarithmic and linear packing-fraction grid, then bisect pressure roots on stable intervals. `"vapor"` chooses the lowest density and `"liquid"` the highest; both return the sole root when only one exists. `"stable"` selects the lowest homogeneous Gibbs energy at the specified composition. It does not perform a mixture stability analysis or flash calculation.

Bubble calculations solve pressure equality and component fugacity equality simultaneously, using logarithmic densities and a logistic vapor composition. Damped Newton steps have a regularized least-squares fallback. Initial estimates come from the equation of state, not reference cases. Results are checked for positive pressure, distinct densities, mechanical stability, outer-root selection, and equality residuals.

Packing fractions are restricted below π/(3√2). A finite search grid cannot guarantee discovery of arbitrarily narrow near-critical root intervals. Bubble phases separated by less than a density ratio of 1.0001 are treated as unresolved. Unsuccessful searches return `converged=false`; invalid inputs and numerical domain failures raise descriptive errors.

There is no shared mutable calculation state, file-based parameter database, association contribution, polar contribution, or ideal-gas heat-capacity model. The unfinished association routine and empirical heat-capacity adjustments in the legacy source are outside this project's scope.

## Validation and review

Run the included tests with:

    julia --project=. test/runtests.jl

The tests contain all 20 disclosed density/caloric rows, all six disclosed fugacity rows, and all nine disclosed binary bubble rows. They also check the Helmholtz pressure identity, component-order invariance, the zero-density limit, pure-component embedding, and invalid inputs. Reference values occur only in tests.

This submission was reasoning-reviewed without tools. Compilation and tests have not been executed. The review checked equation transcription, derivative constraints, SI conversions, entropy reference states, Julia method dispatch, input ownership, root selection, and nontrivial bubble verification.

## Scientific provenance

The mathematical model is from J. Gross and G. Sadowski, *Industrial & Engineering Chemistry Research* 40 (2001), 1244–1260, DOI 10.1021/ie0003887. The migration was informed by Daniel Cordier's supplied Titan Fortran implementation and Cordier et al., *Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers* (2021), arXiv:2107.06348. Example nitrogen/methane parameters follow the supplied Titan fixtures; the implementation accepts arbitrary explicit parameters.
# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for pure fluids and binary mixtures. It uses explicit component parameters and Julia standard libraries only.

The discovery manifest is `submission.toml`; its entry file is `src/TitanPCSAFT.jl`, defining module `TitanPCSAFT`.

## Usage

From the project directory, run `julia --project=. examples/titan.jl`, or start `julia --project=.` and enter:

    using TitanPCSAFT

    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma_A = [3.2992, 3.7039]
    epsilon_K = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    s = evaluate_state(90.0, 1.5e5, x, m, sigma_A,
                       epsilon_K, mass, kij, "liquid")

    p = evaluate_pressure(90.0, s.rho_mol_m3, x, m,
                          sigma_A, epsilon_K, kij)

    b = bubble_point(110.0, x, m, sigma_A, epsilon_K, mass, kij)

The module can also be loaded directly with `include("src/TitanPCSAFT.jl")` followed by `using .TitanPCSAFT`.

## Inputs and outputs

Temperature is K, pressure is Pa, and molar density is mol/m³. Segment diameter `sigma_A` is in angstrom, segment energy `epsilon_K` is epsilon/k in K, and the interface accepts molar masses in g/mol. Returned mass density is kg/m³. Energies are J/mol and entropies are J/(mol K).

All component vectors share one order. Compositions must be nonnegative and sum to one within 1e-10; rounding-level discrepancies are normalized. Interaction matrices must be finite, symmetric, and have zero diagonal. Supplied arrays are copied or read without modification.

`evaluate_state` returns the contract fields plus mass density, residual chemical potentials divided by RT, residual Gibbs energy, packing fraction, pressure residual, and root count. Fugacity coefficients are supplied as `lnphi` to avoid overflow.

`"vapor"` selects the lowest mechanically stable density root and `"liquid"` selects the highest. `"stable"` minimizes molar Gibbs energy among these roots at the specified composition. It is a homogeneous-state choice, not a mixture flash or a global composition-stability analysis.

`evaluate_pressure` accepts zero density and returns the exact ideal-gas limiting values. At positive density it also permits negative calculated pressure on a homogeneous EOS continuation; this does not assert phase stability.

`bubble_point` matches both component chemical potentials and pressure. It returns normalized vapor composition and distinct, mechanically stable liquid and vapor molar densities. Pure endpoints reduce to pure saturation calculations.

Invalid inputs raise `ArgumentError` or `DomainError`. An unsuccessful numerical calculation raises `ConvergenceError`. Successful results contain `converged=true`; a failed or identical-phase bubble solution is never marked converged.

## Thermodynamic conventions

Let `a = Ares/(R*T)`. Helmholtz energy is residual relative to the ideal gas at the same temperature and density. The implementation uses:

- `Z = 1 + rho * da/drho`;
- `Hres = R*T*(-T*da/dT + Z - 1)`, differentiating at fixed molar density and composition;
- `lnphi_i = mu_res_i/(R*T) - log(Z)`;
- `Gres = R*T*(a + Z - 1 - log(Z))`.

The supplied public entropy rows use the ideal-gas reference at the same temperature and density. Accordingly, the required `Sres_J_mol_K` is `-R*(a + T*da/dT)`.

Gross and Sadowski equation A.48 instead uses the same temperature and pressure reference. That entropy is separately returned as `Sres_TP_J_mol_K = Sres_J_mol_K + R*log(Z)`. Thus `Hres - T*Sres_TP = Gres`. The distinction is necessary to reproduce the public table without mixing reference states.

Constants are `R = 8.31446261815324 J/(mol K)`, Avogadro's constant `6.02214076e23 mol⁻¹`, and `1 Å³ = 1e-30 m³`. The implied Boltzmann constant is `R/AVOGADRO`. Public compressibility values labelled Z-1 are compared after adding one.

## Implementation and limits

The Helmholtz model and analytic pressure follow Gross and Sadowski (2001), Appendix A and Table 1. Density factors are cancelled in the hard-sphere formulas, and `log1p` is used for dilute states.

Temperature and independent composition derivatives use complex-step differentiation of the Helmholtz model. Interaction parameters remain fixed during temperature differentiation. No finite temperature differencing, external automatic differentiation package, parameter database, or reference-result lookup is used by the implementation.

Density inversion brackets roots on mechanically stable isotherm segments. Spinodal searches include refinement of local extrema to resolve narrow regions near criticality. Bubble calculations use pure saturation initialization when available, general pressure and composition seeds, and damped Newton iteration in logarithmic densities and vapor composition.

The search is finite and may report failure for difficult parameter sets, very low saturation pressures, or states extremely close to criticality. Coexisting densities must differ by at least 0.01%. Packing fractions are restricted below `pi/(3*sqrt(2))`. Bubble results establish local mechanical stability and phase equilibrium; they do not constitute a global multiphase stability proof.

Association, explicit polar terms, solid properties, ideal-gas heat-capacity correlations, and Titan transport or crust models are outside the frozen interface.

## Validation and migration review

Run the included checks with `julia --project=. test/runtests.jl`, or use `julia --project=. -e 'using Pkg; Pkg.test()'`.

The tests cover all 20 supplied public states, pressure inversion, thermodynamic derivative identities, entropy reference conversion, component permutation, pure endpoints, dilute limits, separate phase roots, bubble fugacity equality, and invalid inputs. Reference data appear only in tests.

This submission was reviewed by reasoning under the tool-free delivery restriction. No Julia compilation or numerical tests were run during preparation. The supplied tests are executable checks, not claims of measured success.

The review corrected the legacy fixed-pressure/dimensional enthalpy differentiation, retained the missing explicit hard-chain composition derivative through differentiation of the complete Helmholtz expression, used mole-fraction-weighted molar mass, and replaced unbounded Newton density updates and process termination with bracketed searches and exceptions. See `docs/scientific_review.md`.

## Attribution

Scientific equations: Joachim Gross and Gabriele Sadowski, “Perturbed-Chain SAFT: An Equation of State Based on a Perturbation Theory for Chain Molecules,” Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887.

Migration source and Titan examples: Daniel Cordier's supplied PC-SAFT-Titan Fortran 2008 implementation and Cordier et al., “Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers” (2021), supplied manuscript arXiv:2107.06348.

The supplied FOUL formatting/timing implementation is not incorporated. All scientific calculations use the explicit arguments; component names and public case identifiers have no role in the EOS.
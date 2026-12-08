# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for explicit one- or two-component parameters. It uses Julia Base only; the optional tests use the standard-library Test module.

The evaluator interface is declared in `submission.toml`; its entry file is `src/TitanPCSAFT.jl`, module `TitanPCSAFT`.

Start Julia in this project with `julia --project=.`. For example:

    using TitanPCSAFT
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    masses = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    state = evaluate_state(
        298.15, 2.0e6, [0.5, 0.5],
        m, sigma, epsilon, masses, kij, "stable"
    )

    pressure = evaluate_pressure(
        298.15, state.rho_mol_m3, [0.5, 0.5],
        m, sigma, epsilon, kij
    )

    bubble = bubble_point(
        110.0, [0.2, 0.8],
        m, sigma, epsilon, masses, kij
    )

Run the supplied examples with `julia --project=. examples/demo.jl`. Run the self-tests with `julia --project=. test/runtests.jl`.

## Inputs and conventions

Temperature is K, pressure Pa, molar density mol/m³, and energies J/mol. Heat and entropy quantities use J/(mol K). Segment diameter is supplied in angstrom; energy parameters are epsilon/k in K. The explicitly named molar-mass input is g/mol and is converted internally to kg/mol. Compositions must be nonnegative and sum to one within floating-point tolerance. The interaction matrix must be finite, symmetric, and have zero diagonal.

Constants are `R = 8.31446261815324 J/(mol K)` and `N_A = 6.02214076e23 mol⁻¹`. One angstrom is exactly 1e-10 m. Consequently, the internal molecular number density in Å⁻³ is the external molar density multiplied by `N_A * 1e-30`.

`Z` is the total compressibility factor, including the ideal-gas contribution of one. The supplied EgiChem display reports `Z - 1`.

The required `Sres_J_mol_K` follows the equal-temperature, equal-density ideal-gas reference used by the supplied public entropy values:

    Ares/(RT) = a
    Hres/(RT) = -T * (∂a/∂T)_rho,x + Z - 1
    Sres/R = -T * (∂a/∂T)_rho,x - a

For the equal-temperature, equal-pressure entropy departure in Gross and Sadowski A.48, use the additional `Sres_PT_J_mol_K` field, which adds `R * log(Z)`. `Gres_J_mol` uses that pressure-reference entropy. This distinction reconciles the public entropy column with the paper's pressure-reference expression.

`lnphi` and `phi` are fugacity coefficients, with `f_i = x_i * phi_i * P`. `mu_res_RT` is the residual chemical potential with the equal-density reference, as in Appendix A.33.

## Scientific implementation

The Helmholtz expression follows Gross and Sadowski (2001), Table 1 and Appendix A, using the Lorentz–Berthelot rules and fixed supplied `kij`. Pressure, chemical potentials, and temperature derivatives are obtained by local forward differentiation of this same expression. Composition derivatives hold total molecular density fixed and do not normalize intermediate seeded compositions.

The implementation includes the explicit derivative of the chain weight in the hard-chain composition derivative. It uses the squared denominator in the middle term of the contact distribution function and the reciprocal compressibility expression C1. These address the typographical issues identified in the supplied material.

A density solve enumerates pressure roots below the close-packing fraction `pi/(3*sqrt(2))` and retains roots with positive isothermal pressure slope. `"vapor"` selects the lowest retained density, `"liquid"` the highest, and `"stable"` the root with the lowest Gibbs energy at the specified composition. A single root is returned for either branch when only one exists. Stable homogeneous selection does not perform a mixture flash or a tangent-plane stability analysis.

Bubble calculations solve both fugacity equalities using independent liquid and vapor density roots. Logarithmic pressure and logit vapor composition enforce admissible iterations. Parameter-based estimates supply starting guesses only; all reported results come from the full PC-SAFT equations. Homogeneous, coincident-phase solutions are excluded. Pure endpoints use a bracketed saturation calculation.

Invalid inputs raise an argument or dimension error. Unsuccessful root or equilibrium calculations raise `ConvergenceError`; they are never returned as converged results. Fixed-density evaluation can legitimately produce negative pressure in a metastable or unstable part of an isotherm. Association, polar terms, empirical ideal-gas heat-capacity fits, and name-based databases are outside this project's scope.

## Provenance and checks

Scientific sources are the supplied [Gross and Sadowski PC-SAFT paper](https://doi.org/10.1021/ie0003887), Daniel Cordier's Titan Fortran implementation, and the supplied Cordier et al. alkanofers paper. Public data are used only in tests. The computational source contains no component identities or reference-result lookup tables.

The included tests cover all 20 public density/Z/caloric states, six fugacity examples, nine binary bubble examples, thermodynamic derivative consistency, component permutation, ideal limits, and invalid inputs.

This frozen submission was reviewed by reasoning only: algebraic density cancellation, units, constant transcription, independent composition derivatives, entropy references, root selection, and rejection of coincident bubble phases were checked. Compilation and numerical tests were not executed in the tool-free attempt.
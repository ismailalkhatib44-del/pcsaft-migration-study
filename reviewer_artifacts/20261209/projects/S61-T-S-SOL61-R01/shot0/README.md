# TitanPCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one or two components. Julia 1.6 or later is required. The calculation module has no dependencies; the tests use the standard-library `Test` module.

The implementation follows Gross and Sadowski, *Industrial & Engineering Chemistry Research* **40** (2001), 1244–1260, DOI: 10.1021/ie0003887, particularly Appendix A and Table 1. Daniel Cordier's supplied PC-SAFT-Titan Fortran implementation, demonstrations, and 2021 alkanofer paper provided the migration context and Titan example parameters.

## Usage

Start Julia in this project with `julia --project=.` and enter:

    using TitanPCSAFT
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.2, 0.8]

    s = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon, mass, kij, "liquid")
    p = evaluate_pressure(90.0, s.rho_mol_m3, x, m, sigma, epsilon, kij)
    b = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

Run the example with `julia --project=. examples/titan.jl`. Run the supplied tests with `julia --project=. test/runtests.jl`.

Inputs use K, Pa, mol/m³, angstrom for `sigma_A`, kelvin for `epsilon_K = epsilon/kB`, and g/mol for component molar mass. Outputs use SI. All vectors and both matrix axes share the component order. Supply normalized mole fractions and a symmetric, zero-diagonal interaction matrix. Missing interactions are never inferred. Fractions within 1e-8 of unit sum are normalized to remove roundoff.

Parameters are explicit and arbitrary within the non-associating model; component names and reference-case identifiers do not enter the calculation. Segment numbers may be positive nonintegers, including values below one. Interaction parameters are constant with temperature.

## Thermodynamic conventions

`Z` includes the ideal-gas contribution: `P = rho_mol_m3 * R * T * Z`. The public table's displayed compressibility field is `Z - 1`.

`Ares_J_mol` is the residual molar Helmholtz energy at the specified density and temperature. `Hres_J_mol` follows A.46, taking the derivative of reduced Helmholtz energy at fixed molar density and composition.

The required `Sres_J_mol_K` follows the supplied public reference table's fixed-density ideal-gas reference:

    Sres(v,T) = -(∂Ares/∂T)rho,x
    Hres = Ares + T*Sres(v,T) + R*T*(Z - 1)

The additional `Sres_PT_J_mol_K` uses the ideal gas at the same pressure and temperature, as in A.47–A.48:

    Sres(P,T) = Sres(v,T) + R*log(Z)
    Gres(P,T) = Hres - T*Sres(P,T)

This distinction explains the entropy values in the frozen public table. Fugacity outputs are natural logarithms: `lnphi = mu_res_over_kT - log(Z)`. Species fugacity is `x[i] * P * exp(lnphi[i])`.

Constants are `R = 8.31446261815324 J/(mol K)`, Avogadro's constant `6.02214076e23 mol^-1`, and one angstrom `1e-10 m`. Pressure uses the required R consistently.

## Algorithms and scope

One residual Helmholtz function generates pressure, temperature derivatives, and unconstrained composition derivatives through a small internal second-order forward differentiation type. Composition derivatives keep molecular density fixed and include the derivative of the explicit chain-composition factor. The hard-sphere expression cancels density factors algebraically and uses `log1p`, making the vacuum and dilute limits regular.

Density calculations bracket pressure extrema and refine roots on intervals with positive pressure slope. `"vapor"` selects the lowest such density and `"liquid"` the highest; either can represent a metastable phase. `"stable"` selects the minimum residual Gibbs energy among homogeneous roots at the requested composition. This selection does not perform a mixture phase split or a global tangent-plane stability analysis.

The bubble solver equates both component fugacities, using log pressure and log vapor composition ratio, damped Newton steps, and several guesses derived from pure-component EOS calculations. Pure liquid-composition endpoints use pure-fluid saturation. A density-separation check excludes trivial one-phase solutions.

Invalid inputs raise clear exceptions. Failed homogeneous root searches raise `ConvergenceError`. An unresolved bubble point returns `converged=false`, a diagnostic message, and NaN numerical outputs. Always check this flag. Closest packing, `eta = pi/(3sqrt(2))`, bounds the density search. The finite extremum scan can miss extremely narrow branches near a critical point; the bubble solver may fail near critical endpoints or for difficult parameter sets. Neither solver treats iteration termination alone as successful equilibrium.

Association, polar contributions, solid heat capacities, and empirical ideal-gas heat-capacity fits are outside the frozen contract. The unfinished Fortran association routine is therefore excluded. Database caches, terminal-formatting helpers, unchecked Newton updates, and the legacy pressure-constrained enthalpy derivative are replaced by explicit parameters, bracketed roots, and consistent Helmholtz derivatives.

## Submission and self-review

The interoperability manifest is `submission.toml`; its entry file is `src/TitanPCSAFT.jl`, module `TitanPCSAFT`.

Reasoning-based review checked units, coefficient order, density conversion, ideal-gas limits, chain differentiation, fugacity identities, both entropy references, phase selection, and exclusion of trivial bubble solutions. The supplied tests cover all 20 public reference states, pressure round trips, independent finite-difference thermodynamic checks, component permutation, invalid inputs, cryogenic phase branches, and binary fugacity equality.

No tools, compiler, or tests were executed during this frozen tool-free attempt. The tests are included for the runner and subsequent users; their execution is not claimed.
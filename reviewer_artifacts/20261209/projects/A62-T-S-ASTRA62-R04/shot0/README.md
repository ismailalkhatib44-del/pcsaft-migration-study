# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for pure fluids and binary mixtures. Component parameters are supplied directly. No database, external solver, or third-party package is required.

The equation of state follows Gross and Sadowski (2001), *Industrial &amp; Engineering Chemistry Research* 40, 1244–1260, DOI 10.1021/ie0003887. The migration also draws on Daniel Cordier's Titan Fortran implementation and Cordier et al. (2021), *Vertical compositional variations of liquid hydrocarbons in Titan’s alkanofers*.

## Quick start

From the project directory, start Julia with `julia --project=.` and enter

    using TitanPCSAFT

    x = [0.20, 0.80]
    m = [1.2414, 1.0000]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    liquid = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon,
                            mass, kij, "liquid")
    vapor = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon,
                           mass, kij, "vapor")

    pressure = evaluate_pressure(90.0, liquid.rho_mol_m3, x,
                                 m, sigma, epsilon, kij)

    bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

    println(liquid.rho_kg_m3)
    println(exp.(liquid.lnphi))
    println(bubble.P_Pa, " ", bubble.y_vapor)

A pure methane calculation uses one-element vectors and a 1 by 1 interaction matrix.

    methane = evaluate_state(298.15, 1.0e6, [1.0], [1.0],
                             [3.7039], [150.030], [16.0425],
                             zeros(1, 1), "stable")

The entry file can also be loaded directly with `include("src/TitanPCSAFT.jl")` followed by `using .TitanPCSAFT`.

## Inputs and outputs

Inputs use kelvin, pascal, mol/m³, segment diameter in angstrom, segment energy divided by Boltzmann's constant in kelvin, and component molar masses in g/mol. The segment number and interaction parameters are dimensionless. Mole fractions must be finite, nonnegative, and sum to one within 1e-10. The interaction matrix must be symmetric with a zero diagonal.

All three interfaces return named tuples. Successful calculations set `converged=true`. Invalid inputs and unsuccessful solves raise descriptive Julia exceptions.

- `evaluate_state` returns `rho_mol_m3`, `rho_kg_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`, `Sres_PT_J_mol_K`, `Gres_J_mol`, and the natural logarithms of the component fugacity coefficients in `lnphi`.
- `evaluate_pressure` returns `P_Pa`, `Z`, and `Ares_J_mol`. It accepts positive molar density and retains signed EOS pressures in the nonmonotonic region.
- `bubble_point` returns `P_Pa`, `y_vapor`, `rho_liquid_mol_m3`, and `rho_vapor_mol_m3`. It requires two components and supports pure-composition endpoints.

`Z` includes the ideal-gas contribution of one. The fugacity of component i is `x[i] * exp(lnphi[i]) * P_Pa`.

## Thermodynamic conventions

The constants are R = 8.31446261815324 J/(mol K), Avogadro's constant = 6.02214076 × 10²³ mol⁻¹, and 1 Å³ = 10⁻³⁰ m³. The model uses temperature-independent supplied interaction parameters.

Writing `a = Ares/(RT)` and taking the temperature derivative at fixed molar density and composition gives

    Hres = RT * (Z - 1 - T * da/dT)
    Sres(T,rho) = -R * (a + T * da/dT)
    Sres(T,P) = Sres(T,rho) + R * log(Z)

The supplied public results satisfy the fixed-density entropy identity `Hres - T*Sres = Ares + RT*(Z-1)`. Accordingly, `Sres_J_mol_K` reports the fixed-density convention. The additional `Sres_PT_J_mol_K` reports the pressure-based convention of Appendix A.48.

The hard-chain contact function follows Appendix A.7. The dispersion compressibility correction uses the reciprocal in A.11. Differentiation of the complete Helmholtz expression retains the explicit composition derivative of the chain-bond term.

## Numerical methods and limits

The pressure kernel uses an analytical density derivative of the reduced Helmholtz energy. Complex-step differentiation supplies temperature and composition derivatives at fixed molar density and the isothermal pressure slope.

The density solver locates mechanically stable intervals by searching for pressure turning points and performs bracketed inversion. Vapor and liquid select the lowest and highest available stable density roots. With one root, both requests return that root. Stable selects the homogeneous root with minimum residual Gibbs energy at the supplied composition. This selection does not perform a two-phase flash.

The binary bubble solver enforces equal pressure and both component fugacities. It uses a damped Newton iteration in logarithmic vapor density and composition odds, with multiple starting points. It rejects coincident phases and checks pressure closure on both branches. The model excludes association and polar contributions. The upper packing-fraction bound is π/(3√2). Extremely close critical points and cases without a distinct vapor-liquid solution may produce a convergence error.

## Submission and validation

The discovery manifest is `submission.toml`. The Julia entry file is `src/TitanPCSAFT.jl`.

Run the included checks with `julia --project=. test/runtests.jl`. They cover all 20 supplied public reference states, thermodynamic derivative identities, pressure round trips, phase selection, component permutation, binary fugacity equality, the dilute limit, and invalid inputs.

A reasoning-based review covered the equations, unit conversions, entropy convention, composition derivatives, branch selection, and interface names. Compilation and numerical tests were not executed during the frozen tool-free submission.
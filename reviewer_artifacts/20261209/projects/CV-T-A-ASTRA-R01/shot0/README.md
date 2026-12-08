# TitanPCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one or two components. It implements the Gross–Sadowski hard-chain and dispersion model using explicit parameters. No external packages, databases, executables, or network access are required.

The interoperability manifest is `submission.toml`; its entry file is `src/TitanPCSAFT.jl`, defining module `TitanPCSAFT`.

## Usage

From the project directory, start `julia --project=.` and enter:

    using TitanPCSAFT

    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    state = evaluate_state(110.0, 5e5, x, m, sigma, epsilon, mass, kij, "liquid")
    pressure = evaluate_pressure(110.0, state.rho_mol_m3, x, m, sigma, epsilon, kij)
    bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

Run the recreated Titan example with `julia --project=. examples/demo.jl`.

All component vectors share one ordering. Temperature is K, pressure Pa, density mol/m³, energy J/mol, and entropy J/(mol K). As specified by the function arguments, segment diameters are Å, epsilon/k is K, and input molar masses are g/mol. The additional mass-density output is kg/m³.

Composition must be nonnegative and sum to one within 1e-8; accepted roundoff is normalized. Interaction matrices must be finite, symmetric, and have zero diagonals. Component parameters and molar masses must be positive.

## Thermodynamic conventions

`Z` includes the ideal contribution of one. `Ares_J_mol` is the Helmholtz departure from an ideal gas at equal temperature, density, and composition. `Hres_J_mol` uses the fixed-density temperature derivative of reduced residual Helmholtz energy:

    Hres/(RT) = -T * (∂ares/∂T)rho,x + Z - 1

The supplied public entropy values follow the equal-temperature, equal-density convention. Accordingly:

    Sres_J_mol_K = -R * (ares + T * (∂ares/∂T)rho,x)

The separate `Sres_PT_J_mol_K` gives the equal-temperature, equal-pressure convention in Gross–Sadowski A.48:

    Sres_PT = Sres + R*log(Z)

`Gres_J_mol` uses the equal-pressure convention. Fugacity coefficients satisfy `lnphi = mu_res_over_RT - log(Z)` and `sum(x .* lnphi) = Gres/(RT)`.

Constants are R = 8.31446261815324 J/(mol K), Avogadro's constant = 6.02214076e23 mol⁻¹, and 1 Å = 1e-10 m. The implied Boltzmann constant is R/NA. Each supplied kij is temperature independent during a calculation and its temperature derivatives.

## Numerical behavior

A common Helmholtz kernel provides all properties. Pressure uses the analytic density derivative. Complex-step derivatives provide composition and temperature derivatives without subtractive finite-difference cancellation. Composition derivatives hold total molar density fixed and vary mole fractions independently internally.

Density searches isolate mechanically stable intervals using pressure slopes, refine nearby slope extrema, and solve bracketed pressure equations. Packing fractions are restricted below 0.74048. `"vapor"` selects the lowest stable density root and `"liquid"` the highest; both return the same root when only one exists. `"stable"` selects the lowest homogeneous Gibbs energy among these roots. This selection does not perform a mixture flash or establish global stability against changes in composition.

Bubble calculations solve component fugacity equality with normalized vapor composition. They use damped Newton iteration in logarithmic pressure and composition coordinates, with a pressure-bracketing fallback. Distinct positive phase densities and final pressure/fugacity residuals are required. Binary endpoints and pure-fluid saturation are supported through the scalar fallback. A bubble point need not exist at every temperature and liquid composition.

Invalid inputs raise clear errors. Failed state or pressure calculations raise `ConvergenceError` or `DomainError`. Failed bubble calculations return `converged=false` and a diagnostic message. Always inspect `converged`. Extremely close critical phases, unusual parameter sets, or roots outside the bounded packing domain may not be resolved.

## Scientific provenance and migration decisions

The equations and universal coefficients follow Gross and Sadowski, *Industrial & Engineering Chemistry Research* 40 (2001), 1244–1260, especially Table 1 and Appendix A. The supplied Titan Fortran implementation by Daniel Cordier and its documentation informed the migration. The example parameters are the supplied Titan nitrogen/methane values, also discussed in Cordier et al., *Vertical compositional variations of liquid hydrocarbons in Titan’s alkanofers* (2021).

The implementation retains the squared denominator in the contact radial distribution function, the reciprocal definition of C1, and the full derivative of the chain term, including the composition derivative omitted from the printed A.35. It replaces unconstrained Newton density updates and computes caloric derivatives at fixed density. No compound-name matching or reference-case dispatch occurs in production code.

Association, polar contributions, empirical ideal-gas heat capacities, solid heat capacities, diffusion models, and full phase-envelope continuation are outside the frozen interface and are not implemented.

## Validation status

The project was reviewed by reasoning only in the required tool-free delivery environment. No compilation or test execution was performed, and no numerical pass is claimed.

The self-review checked SI conversions, the zero-density limit, coefficient transcription, pressure/Helmholtz consistency, independent composition derivatives, caloric reference conventions, phase-root selection, and equilibrium verification.

The included tests cover all 20 supplied density/caloric rows, six fugacity rows, nine bubble rows, component permutation, thermodynamic identities, and invalid inputs. Execute them with:

    julia --project=. test/runtests.jl

Alternatively, use Julia's standard `Pkg.test()` workflow.
# GrossPCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one or two components, based on the supplied Gross Fortran implementation and Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887.

Julia 1.9 or later is required. Only Julia standard libraries are used. There are no component databases, external programs, or runtime downloads.

## Loading and use

Start Julia with `julia --project=.` and enter:

    using GrossPCSAFT

    x = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    state = evaluate_state(298.15, 2e6, x, m, sigma, epsilon,
                           mass, kij, "stable")
    pressure = evaluate_pressure(298.15, state.rho_mol_m3,
                                 x, m, sigma, epsilon, kij)
    bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

Alternatively, `include("src/GrossPCSAFT.jl"); using .GrossPCSAFT` loads the module directly.

All public routines return named tuples. Check `converged` before using results. Invalid inputs raise descriptive errors. An unsuccessful homogeneous density search raises an error. An unsuccessful bubble search returns `converged=false`, NaN outputs, and a message.

## Units and conventions

- Temperature: K; pressure: Pa.
- Density: mol/m³; additional mass density: kg/m³.
- Segment number: dimensionless; `sigma_A`: angstrom; `epsilon_K`: epsilon divided by Boltzmann's constant in K.
- Input molar mass: g/mol.
- Residual Helmholtz and enthalpy: J/mol; residual entropy: J/(mol K).
- `Z` is the total compressibility factor, including the ideal contribution.
- `kij` is a constant symmetric matrix with zero diagonal.
- Compositions must be nonnegative and sum to one within 1e-8. Only roundoff-sized normalization is performed.

The gas constant is exactly the contract value, R = 8.31446261815324 J/(mol K). Avogadro's constant is 6.02214076e23 mol⁻¹. Internally, molecular number density is expressed in angstrom⁻³, using rho_number = rho_molar * NA * 1e-30.

`Ares_J_mol` and `Sres_J_mol_K` use an ideal-gas reference at the same temperature, density, and composition. The additional `Sres_TP_J_mol_K` uses an ideal-gas reference at the same temperature, pressure, and composition, as do `Gres_J_mol` and the fugacity coefficients. Ideal-gas enthalpy is independent of density.

Writing `ares = Ares/(R*T)` and taking its temperature derivative at fixed density and composition:

    Hres / (R*T) = -T * dares_dT_at_density + Z - 1
    Sres / R = -T * dares_dT_at_density - ares
    Sres_TP = Sres + R*log(Z)
    Gres = Hres - T*Sres_TP
    Gres / (R*T) = sum(x .* lnphi)

The entropy repair changes the reference convention of the required `Sres_J_mol_K` output. The disclosed discrepancies are explained by the R*log(Z) conversion in Appendix A.47: the public entropy values use the same-density reference, while the prior artifact returned the same-pressure reference from A.48. The original same-pressure entropy remains available under its explicit additional field. No EOS coefficients, derivatives, pressure calculations, density selection, fugacity calculations, or bubble algorithms were changed.

## Numerical implementation

The Helmholtz expression includes the hard-sphere, chain, and dispersion contributions, temperature-dependent segment diameters, Lorentz–Berthelot combining rules, and the full-precision supplied Fortran dispersion coefficients.

Pressure is evaluated analytically. Temperature and independent-composition derivatives use complex-step differentiation of the same analytic Helmholtz expression. The composition derivatives hold number density fixed and do not renormalize perturbed compositions.

The reciprocal correction to printed equation A.11 is included. Differentiating the complete chain energy also retains the explicit chain-composition term omitted from printed equation A.35. The implementation avoids zero-density divisions, implicit typing, COMMON blocks, uninitialized caloric outputs, and stale properties after a density iteration.

Homogeneous density calculations locate spinodals on a logarithmic/linear packing-fraction grid and bracket pressure roots on the resulting intervals. Mechanically unstable roots are excluded. `"vapor"` selects the lowest-density root, `"liquid"` the highest, and `"stable"` the lowest residual Gibbs energy among roots at the supplied composition. When only one root exists, all three choices select it. `"stable"` does not perform a mixture flash or a global composition-stability test.

Bubble calculations solve pressure equality and component chemical-potential equality simultaneously in bounded density and composition coordinates. Multiple generic initial guesses, damped Newton steps, pressure checks, and independent density-branch checks are used. Pure endpoints are reduced to pure saturation calculations.

The supported packing fraction is below pi/(3*sqrt(2)). A finite grid and finite multistart search cannot guarantee every possible phase boundary for arbitrary parameters. Near-critical coexistence with liquid/vapor molar-density ratios below 1.005 is deliberately reported as unresolved. No association, polar contribution, temperature-dependent kij, ideal-gas heat capacity, or global flash calculation is provided.

## Validation and delivery note

The manifest is `submission.toml`; the entry file is `src/GrossPCSAFT.jl`.

Run the included tests with:

    julia --project=. test/runtests.jl

Tests cover input validation, the zero-density limit, selected public density/caloric values, all 20 disclosed entropy values, all six disclosed fugacity examples, all nine disclosed bubble examples, pressure differentiation, both entropy reference conventions, Gibbs/fugacity identities, and component permutation. The entropy derivative is independently checked using finite differences of dimensional Helmholtz energy at fixed density.

No tools, compilation, or tests were executed during this repair. Review was algebraic: the entropy conversion was checked against Appendix A.47–A.50 and the disclosed discrepancies. The supplied evaluation report establishes the prior artifact's fugacity and bubble passes; no execution-based pass claim is made for this repaired artifact.
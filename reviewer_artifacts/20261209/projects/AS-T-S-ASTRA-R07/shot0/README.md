# TitanPCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one or two
components, based on the supplied Daniel Cordier Titan implementation and
Gross and Sadowski (2001), DOI 10.1021/ie0003887, especially Appendix A.

Only Julia standard libraries are required. Use Julia 1.9 or later:

    julia --project=. examples/demo.jl
    julia --project=. -e 'using Pkg; Pkg.test()'

The interoperability manifest is `submission.toml`; its entry file is
`src/TitanPCSAFT.jl`, defining module `TitanPCSAFT`.

## Usage

    using TitanPCSAFT

    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    masses = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    s = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon,
                       masses, kij, "liquid")
    p = evaluate_pressure(90.0, s.rho_mol_m3, x, m, sigma, epsilon, kij)
    b = bubble_point(110.0, x, m, sigma, epsilon, masses, kij)

Arguments follow the frozen contract. Temperature is K, pressure Pa, density
mol/m3, segment diameter angstrom, segment energy epsilon/k in K, and input
molar mass g/mol. Energies are J/mol, entropy J/(mol K), and supplementary
mass densities kg/m3. Component order is preserved. Parameters are explicit:
there is no compound database, name recognition, or reference-case lookup.

Compositions must be nonnegative and sum to one within 1e-8; accepted roundoff
is normalized on a private copy. Interaction matrices must be finite, symmetric,
and have zero diagonal. Their values are held constant during temperature
differentiation. No input array is modified.

## Thermodynamic conventions

`Z` is the full compressibility factor, including its ideal contribution of one.
`Ares_J_mol` is residual Helmholtz energy relative to the ideal gas at equal
temperature and density. `Hres_J_mol` follows equation A.46, differentiating
the dimensionless Helmholtz energy at fixed molar density and composition.

The supplied public entropy numbers use the equal-temperature, equal-density
reference. Consequently the required `Sres_J_mol_K` is

    Sres/R = -a - T * (da/dT)_rho,x

The additional `Sres_PT_J_mol_K` is the equal-temperature, equal-pressure
departure from equation A.48:

    Sres_PT = Sres + R * log(Z)

These definitions imply
`Hres = Ares + T*Sres + R*T*(Z-1)`.
The additional Gibbs departure uses the equal-T,P reference.
`lnphi` contains natural logarithms of fugacity coefficients, with
`f_i = x_i * P * exp(lnphi_i)`.

Constants are R = 8.31446261815324 J/(mol K) and
Avogadro's constant = 6.02214076e23 mol^-1.
One angstrom is 1e-10 m; the corresponding Boltzmann constant is R/NA.

## Numerical behavior and scope

A single Helmholtz kernel supplies the hard-chain and dispersion terms.
Pressure uses the analytic density derivative. Temperature and independent
composition derivatives use complex-step differentiation of that kernel.
This automatically includes the chain-composition term missing from printed
equation A.35 but present in the supplied Fortran implementation.

Pressure extrema partition the density search into branches. `"vapor"` selects
the lowest mechanically stable density, `"liquid"` the highest, and `"stable"`
the root with minimum homogeneous Gibbs energy at the supplied composition.
If only one root exists, all three requests select it. This homogeneous
selection is not a mixture flash or a test against arbitrary composition splits.

Binary bubble calculations solve pressure and both chemical-potential
equalities using damped Newton iterations, several parameter-derived seeds,
and explicit rejection of identical-phase solutions. Pure-composition
endpoints use saturation fugacity equality. Returned bubble solutions are
checked against the liquid and vapor density branches.

All successful results contain `converged=true`. Invalid arguments throw
`ArgumentError`; unresolved numerical calculations throw `ConvergenceError`.
An imposed fixed density can produce negative pressure or mechanical
instability; the pressure interface reports that mathematical EOS value.
The supported packing fraction is below pi/(3*sqrt(2)).

Association, polar contributions, ideal-gas heat capacities, transport,
solid properties, and geothermal/diffusion models are outside this project.
The source's empirical heat-capacity adjustments and unfinished association
routine are therefore not carried into the EOS. Finite branch scans can fail
near coalescing extrema; bubble states with a liquid/vapor density ratio below
1.0001 are deliberately unresolved. Failures do not establish absence of
physical equilibrium.

## Review and validation status

The submission was reviewed by reasoning only under the tool-free envelope;
no Julia compilation, execution, or numerical tests were performed.

The included executable tests cover all 20 supplied rounded public states,
pressure reconstruction, thermodynamic identities, dilute limits, component
permutation, input rejection, distinct cryogenic branches, and binary fugacity
equality. Reference numbers occur only in tests. The static review checked
Table 1 coefficients, density conversions, the reciprocal C1 and negative C2,
the squared contact-value denominator, independent composition derivatives,
and the public entropy reference.

Scientific provenance: Gross and Sadowski, Industrial & Engineering Chemistry
Research 40 (2001), 1244–1260; Daniel Cordier's supplied PC-SAFT-Titan Fortran
implementation; and Cordier et al. (2021), “Vertical compositional variations
of liquid hydrocarbons in Titan's alkanofers.” The supplied Titan example
parameters are retained explicitly in `examples/demo.jl`.
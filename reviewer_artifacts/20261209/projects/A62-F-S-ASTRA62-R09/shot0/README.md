# ChainEOS

Self-contained Julia implementation of non-associating PC-SAFT for pure fluids and binary mixtures. The scientific basis is Gross and Sadowski (2001), Industrial &amp; Engineering Chemistry Research 40, 1244–1260, DOI 10.1021/ie0003887, especially Table 1 and Appendix A.

The project uses Julia Base exclusively and needs no external packages or parameter database.

## Loading and usage

Start Julia in the project directory with `julia --project=.` and enter the following commands.

    using ChainEOS

    m = [1.2414, 1.0000]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.030; 0.030 0.0]
    x = [0.5, 0.5]

    s = evaluate_state(298.15, 2.0e6, x, m, sigma, epsilon, mass, kij, "stable")
    p = evaluate_pressure(298.15, s.rho_mol_m3, x, m, sigma, epsilon, kij)

    b = bubble_point(300.0, [0.5, 0.5], [2.0020, 3.0576],
                     [3.6184, 3.7983], [208.110, 236.770],
                     [44.0956, 86.1754], zeros(2, 2))

A pure-fluid example uses one-element vectors and a one-by-one interaction matrix.

    methane = evaluate_state(298.15, 1.0e6, [1.0], [1.0],
                             [3.7039], [150.03], [16.0425],
                             zeros(1, 1), "stable")

The module can also be loaded through `include("src/ChainEOS.jl")` followed by `using .ChainEOS`.

## Inputs and conventions

- Temperature is in K, pressure in Pa and molar density in mol/m³.
- Segment number `m` is dimensionless, `sigma_A` is in angstrom and `epsilon_K` is the segment energy divided by Boltzmann's constant in K.
- Molar masses are supplied in g/mol. The additional mass-density output is in kg/m³.
- Composition vectors contain nonnegative mole fractions summing to one within 1e-8. The interaction matrix is symmetric with zero diagonal.
- The gas constant is 8.31446261815324 J/(mol K). Avogadro's constant is 6.02214076e23 mol⁻¹. Internal molecular number density in inverse cubic angstrom equals the SI molar density times 6.02214076e-7.
- `Z` is the full compressibility factor. `lnphi` contains natural logarithms of fugacity coefficients in input order.
- `Ares_J_mol` is the residual Helmholtz energy at equal temperature and density. `Hres_J_mol` is the enthalpy departure.
- `Sres_J_mol_K` uses the equal-temperature, equal-density ideal-gas reference implied by the supplied public values. It satisfies Sres = (Hres − Ares)/T − R(Z − 1). The equal-temperature, equal-pressure entropy departure of Appendix A.48 is also available as `Sres_TP_J_mol_K`, obtained by adding R ln(Z).

## Numerical method

The model evaluates the hard-chain and two dispersion contributions to reduced Helmholtz energy. The pressure derivative is analytic. Temperature and composition derivatives use complex-step differentiation of the complete Helmholtz expression at fixed molar density. In binary systems the composition derivative follows the normalized direction (1, −1).

The density solver locates mechanical stability intervals in packing fraction and brackets pressure roots on increasing branches. `"vapor"` selects the lowest admissible density and `"liquid"` the highest. `"stable"` minimizes homogeneous Gibbs energy among the roots at the specified composition. This selection does not perform a composition-changing flash.

The bubble solver enforces pressure and chemical-potential equality using damped Newton iterations in logarithmic density and composition coordinates. It checks mechanical stability, local composition stability, density separation and the vapor and liquid branches. Pure composition endpoints use saturation equations.

Invalid inputs raise descriptive exceptions. A fixed-density calculation can return negative pressure inside an unstable or stretched region. An unavailable homogeneous density raises an error. An unsuccessful bubble calculation returns `converged=false` and NaN results. Very close to criticality, the distinct-phase criterion can exclude nearly coincident solutions. The bubble solver does not establish global stability against additional liquid phases.

## Verification and submission note

The evaluator manifest is `submission.toml`. Its entry file is `src/ChainEOS.jl`.

Run `julia --project=. test/runtests.jl` to execute the supplied self-checks. They cover all 20 public reference states, pressure inversion, thermodynamic identities, a Helmholtz density derivative, component-order symmetry, the dilute limit, binary phase-equilibrium consistency and invalid composition rejection.

The one-shot review was reasoning-based. It included checking the coefficient transcription, density conversion, chain-contact factorization, dispersion derivatives, entropy reference and coexistence Jacobian. Compilation and numerical tests were not executed in the tool-free submission environment.
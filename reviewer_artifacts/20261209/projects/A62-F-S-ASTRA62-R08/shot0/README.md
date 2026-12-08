# ChainSAFT

A self-contained Julia implementation of non-associating PC-SAFT for pure fluids and binary mixtures with explicit component parameters. The implementation follows Gross and Sadowski (2001), Table 1 and Appendix A, DOI 10.1021/ie0003887.

The evaluator manifest is `submission.toml`. The entry file is `src/ChainSAFT.jl`, which defines module `ChainSAFT`. Julia 1.6 or later is required. The calculation code uses Julia Base exclusively.

## Quick start

From the project directory, start `julia --project=.` and enter the following expressions.

    using ChainSAFT

    m = [1.2414, 1.0000]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.030; 0.030 0.0]
    x = [0.5, 0.5]

    state = evaluate_state(298.15, 8.0e6, x, m, sigma, epsilon,
                           mass, kij, "stable")

    fixed = evaluate_pressure(298.15, 3431.49, x, m,
                              sigma, epsilon, kij)

    bubble = bubble_point(110.0, [0.30, 0.70], m, sigma,
                          epsilon, mass, kij)

    if bubble.converged
        println(bubble.P_Pa)
        println(bubble.y_vapor)
    end

For a pure fluid, use one-element vectors and a one-by-one interaction matrix.

    methane = evaluate_state(298.15, 1.0e6, [1.0], [1.0],
                             [3.7039], [150.030], [16.0425],
                             zeros(1, 1), "stable")

The file can also be loaded directly with `include("src/ChainSAFT.jl")` followed by `using .ChainSAFT`.

## Inputs and units

All component vectors share the same ordering. Mole fractions must be finite, nonnegative and sum to one within 1e-8. Segment counts may be nonintegral. The interaction matrix must be symmetric with a zero diagonal.

| Quantity | Unit |
|---|---|
| Temperature | K |
| Pressure | Pa |
| Molar density | mol/m³ |
| Mass density | kg/m³ |
| Segment diameter `sigma_A` | Å |
| Segment energy `epsilon_K` | K, expressed as epsilon/k |
| Input molar mass | g/mol |
| Residual molar energies | J/mol |
| Residual molar entropy | J/(mol K) |

The gas constant is 8.31446261815324 J/(mol K). Avogadro's constant is 6.02214076 × 10²³ mol⁻¹. Molecular number density in Å⁻³ equals molar density multiplied by Avogadro's constant and 10⁻³⁰. The interaction parameter is temperature independent.

## Thermodynamic conventions

`Z` includes the ideal-gas contribution. `Ares_J_mol` is the molar residual Helmholtz energy at the specified temperature and density.

The supplied public entropy values follow the fixed-temperature, fixed-volume residual convention. `Sres_J_mol_K` therefore satisfies

    Hres = Ares + T*Sres + RT*(Z - 1)

The additional field `Sres_TP_J_mol_K` gives the pressure-referenced residual entropy from Appendix A.47, obtained by adding `R*log(Z)` to the volume-referenced value.

`lnphi` contains natural logarithms of fugacity coefficients in input component order. Component fugacity is `x[i]*P*exp(lnphi[i])`.

## Numerical method

The Helmholtz formulation combines the hard-chain and dispersion contributions. Moment ratios and factored contact functions give an analytic dilute limit. An internal second-order differential type propagates density, temperature and composition derivatives through the same free-energy expression. Composition differentiation includes the explicit composition dependence of the chain bonding term.

Density inversion locates positive-slope branches in packing fraction and applies safeguarded Newton iteration. `"vapor"` selects the lowest-density mechanical root and `"liquid"` selects the highest. A single mechanical root serves both requests. `"stable"` selects the root with minimum molar Gibbs energy at the supplied composition. This is homogeneous root selection and does not perform a mixture flash.

The bubble solver uses coupled pressure and chemical-potential equations in logarithmic density and composition variables. It checks local stability, distinct phase densities, pressure inversion and component fugacity equality. Endpoint compositions are supported. Near critical points or outside the accessible two-phase region, a solution may be unavailable. The solver does not implement a global search for competing liquid-liquid equilibria.

Packing fractions above π/(3√2) are excluded. Fixed-density evaluation permits negative calculated pressures on the mathematical isotherm. Invalid input raises a descriptive exception. Failed density inversions and unsuccessful bubble searches return `converged=false` with unavailable numerical results represented by `NaN`.

## Verification

Run `julia --project=. test/runtests.jl` from the project root.

The included tests cover all 20 supplied public states, pressure inversion, free-energy derivative identities, fugacity derivatives, component permutation, pure limits, subcritical phase selection, bubble equilibrium and invalid inputs. Public expected values appear only in the tests.

The one-shot self-review checked the Table 1 coefficients, density conversion, hard-sphere moment reduction, dispersion mixing rules, differential propagation, entropy convention, Gibbs root selection and coupled bubble equations by reasoning. The delivery environment provided no compiler or execution tools, so the project and tests have not been executed before submission.
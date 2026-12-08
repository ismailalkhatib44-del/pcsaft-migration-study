# ChainSAFT

A self-contained Julia implementation of non-associating PC-SAFT for pure fluids and binary mixtures. All component parameters are supplied explicitly. The calculation requires only Julia Base.

The evaluator manifest is `submission.toml`. The module entry file is `src/ChainSAFT.jl`.

## Usage

Start Julia with `julia --project=.` in the project directory.

    using ChainSAFT

    m = [1.2414, 1.0000]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.030; 0.030 0.0]
    x = [0.50, 0.50]

    s = evaluate_state(298.15, 8.0e6, x, m, sigma, epsilon,
                       mass, kij, "stable")
    println(s)

    p = evaluate_pressure(298.15, s.rho_mol_m3, x,
                          m, sigma, epsilon, kij)
    println(p.P_Pa)

    b = bubble_point(320.0, [0.4, 0.6],
                     [2.0020, 3.0576], [3.6184, 3.7983],
                     [208.110, 236.770], [44.0956, 86.1754],
                     zeros(2, 2))
    println(b)

For a pure fluid, supply one-element component vectors, `[1.0]` for composition and `zeros(1, 1)` for the interaction matrix. The binary bubble interface also accepts pure composition endpoints.

## Inputs and units

| Quantity | Unit or convention |
|---|---|
| Temperature | K |
| Pressure | Pa |
| Molar density | mol/m³ |
| Mass density | kg/m³ |
| Segment number | Dimensionless, positive |
| Segment diameter | Å |
| Segment energy divided by Boltzmann's constant | K |
| Input molar mass | g/mol |
| Composition | Nonnegative mole fractions summing to one |
| Interaction matrix | Symmetric, dimensionless, zero diagonal |
| Molar energies | J/mol |
| Molar entropy | J/(mol K) |

The gas constant is 8.31446261815324 J/(mol K). The Avogadro constant is 6.02214076 × 10²³ mol⁻¹. Multiplying molar density by the Avogadro constant and 10⁻³⁰ gives molecular number density in Å⁻³.

## Thermodynamic conventions

The model follows Gross and Sadowski, *Industrial & Engineering Chemistry Research* 40 (2001), 1244–1260, DOI 10.1021/ie0003887, and the supplied Gross Fortran property routines. The dispersion constants retain the precision of `PERTPAR`. The compressibility expression in equation A.11 includes the reciprocal specified in the source correction.

`Z` is the full compressibility factor. `Ares_J_mol` is the molar residual Helmholtz energy at fixed temperature and density.

The supplied public entropy values satisfy the equal-density identity

    Sres = (Hres - Ares - RT*(Z - 1))/T

Accordingly, `Sres_J_mol_K` uses that convention. The additional field `Sres_TP_J_mol_K` includes the `R*log(Z)` correction from Appendix A. `Gres_J_mol` uses the equal-pressure reference. `lnphi` contains natural logarithms of fugacity coefficients in input component order.

## Numerical method and limitations

The implementation differentiates one residual Helmholtz expression using a local second-order differential type. Temperature derivatives hold molar density and composition fixed. Composition derivatives follow the normalized binary composition constraint.

Density calculations locate increasing pressure branches and apply bracketed Newton iterations. The vapor selector chooses the lowest physical density root and the liquid selector chooses the highest. Both selectors return the unique root when only one exists. The stable selector minimizes homogeneous molar Gibbs energy over the available mechanically stable roots at the supplied composition.

Binary bubble calculations enforce pressure equality and solve the two chemical potential equalities using damped Newton steps. The solver checks phase separation and local stability. Pure endpoints use a bracketed Gibbs-energy equality.

The physical packing fraction is limited to π/(3√2). Fixed-density evaluations can return negative calculated pressure in unstable regions. Invalid inputs and unsuccessful inversions or equilibrium searches raise descriptive errors. Successful results include `converged=true`.

The stable homogeneous calculation does not perform a multicomponent flash or a global tangent-plane stability search. Association, explicit polar terms and multiphase liquid equilibria are outside the implementation. Extremely near-critical coexistence can be unresolved because the bubble solver rejects collapsed phase pairs.

## Verification

Run the bundled checks with `julia --project=. test/runtests.jl`.

The suite includes all 20 supplied public homogeneous states, pressure round trips, independent finite-difference checks of Helmholtz derivatives, fugacity and Gibbs identities, component permutation, dilute limits, pure endpoints, bubble equilibrium and invalid inputs. Public reference values appear only in the tests.

The submission was reviewed analytically for coefficient scaling, density conversion, the A.11 correction, derivative propagation, entropy references, fugacity normalization and phase-root selection. Compilation and numerical execution were unavailable in the frozen tool-free delivery environment. The bundled tests have not been run.
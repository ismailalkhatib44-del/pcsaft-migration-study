# ChainSAFT

Self-contained Julia implementation of non-associating PC-SAFT for pure fluids and binary mixtures. All component and interaction parameters are supplied explicitly. The calculation uses Julia Base and the optional tests use the Test standard library.

## Loading and usage

Start Julia from the project directory with `julia --project=.`.

    using ChainSAFT

    m = [1.2414, 1.0000]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.030; 0.030 0.0]
    x = [0.5, 0.5]

    s = evaluate_state(298.15, 8e6, x, m, sigma, epsilon,
                       mass, kij, "stable")
    println(s)

    p = evaluate_pressure(298.15, s.rho_mol_m3, x,
                          m, sigma, epsilon, kij)
    println(p.P_Pa)

For a pure component, supply single-entry vectors, composition `[1.0]` and a `zeros(1,1)` interaction matrix.

A binary bubble calculation for propane and n-hexane can be made with

    bp = bubble_point(300.0, [0.5, 0.5],
                      [2.0020, 3.0576],
                      [3.6184, 3.7983],
                      [208.110, 236.770],
                      [44.0956, 86.1754],
                      zeros(2,2))
    println(bp)

Check `bp.converged` before using the equilibrium results.

## Units and conventions

| Quantity | Unit |
|---|---|
| Temperature | K |
| Pressure | Pa |
| Molar density | mol/m³ |
| Mass density | kg/m³ |
| Segment diameter | Å |
| Segment energy divided by Boltzmann's constant | K |
| Input molar mass | g/mol |
| Residual molar energies | J/mol |
| Residual molar entropy | J/(mol K) |

Segment numbers, mole fractions, interaction parameters, compressibility factors and log fugacity coefficients are dimensionless. Compositions must sum to one within 1e-8. The interaction matrix must be symmetric with a zero diagonal.

The gas constant is 8.31446261815324 J/(mol K). Avogadro's constant is 6.02214076 × 10²³ mol⁻¹. Multiplying molar density by Avogadro's constant and 10⁻³⁰ gives molecular number density in Å⁻³.

`Z` includes the ideal contribution of one. `lnphi` contains natural logarithms in the original component order.

The public reference entropy values satisfy the constant-volume residual identity

    Sres = (Hres - Ares)/T - R*(Z - 1).

Accordingly, `Sres_J_mol_K` uses an ideal gas at the same temperature and molar volume. `Sres_TP_J_mol_K` gives the equal-temperature, equal-pressure residual entropy obtained by adding `R*log(Z)`, as in Appendix A.47. `Gres_J_mol` uses the equal-pressure reference.

## Scientific implementation

The model follows Gross and Sadowski, *Industrial & Engineering Chemistry Research* 40 (2001), 1244–1260, DOI 10.1021/ie0003887. It uses the universal constants of Table 1 and the non-associating hard-chain and dispersion Helmholtz contributions of Appendix A.

The pressure expression is the analytic density derivative of the reduced residual Helmholtz energy. Complex-step differentiation of the complete energy supplies the temperature and composition derivatives at fixed molar density. Differentiating along the binary composition simplex supplies the chemical-potential difference needed in A.33 and includes the explicit composition dependence of the chain connectivity term.

Density inversion locates isotherm turning points and brackets increasing-pressure branches up to the close-packing limit. `"vapor"` and `"liquid"` select the lowest and highest mechanically stable density roots. Both select the sole root when only one exists. `"stable"` minimizes residual Gibbs energy among homogeneous roots at the requested composition. This selection does not perform a mixture flash.

The bubble solver enforces equal component fugacities and equal pressure. It uses logarithmic vapor composition ratios, pressure iteration, and independent checks of the final phase densities and fugacity residuals. Pure-component composition endpoints are supported within the binary interface. Critical or nearly coincident phases, missing equilibrium solutions and unsuccessful iterations can produce `converged=false` with NaN result fields. The solver is intended for vapor-liquid equilibrium and does not perform global liquid-liquid stability analysis.

Invalid inputs raise descriptive exceptions. Fixed-density pressure also permits the zero-density ideal-gas limit and evaluates the homogeneous equation on mechanically unstable portions of an isotherm.

## Verification and submission

The discovery manifest is `submission.toml` and the entry file is `src/ChainSAFT.jl`.

Run the included checks from the project directory with `julia --project=. test/runtests.jl`.

The test suite covers eight supplied public states, pressure inversion, independent finite-difference thermodynamic identities, component permutation, multiple density roots, the dilute limit, bubble equilibrium closure and invalid inputs.

A reasoning-based review checked the coefficient transcription, density conversion, pressure derivative, composition derivative, entropy reference and phase-selection logic. The frozen tool-free delivery environment did not permit compilation or execution of these tests. Runtime verification remains pending.
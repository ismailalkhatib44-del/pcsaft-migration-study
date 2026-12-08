# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for pure fluids and binary mixtures. It uses explicit component parameters and requires only Julia Base for calculations.

## Getting started

From the project directory, start Julia with `julia --project=.` and enter the following commands.

    using TitanPCSAFT

    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.030; 0.030 0.0]
    x = [0.20, 0.80]

    liquid = evaluate_state(90.0, 150000.0, x, m, sigma,
                            epsilon, mass, kij, "liquid")

    vapor = evaluate_state(90.0, 150000.0, x, m, sigma,
                           epsilon, mass, kij, "vapor")

    check = evaluate_pressure(90.0, liquid.rho_mol_m3,
                              x, m, sigma, epsilon, kij)

    bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

    methane = evaluate_state(298.15, 1.0e6, [1.0], [1.0],
                             [3.7039], [150.03], [16.0425],
                             zeros(1, 1), "stable")

Inspect named fields such as `liquid.rho_mol_m3`, `liquid.lnphi`, `check.P_Pa` and `bubble.y_vapor`.

The entry file can also be loaded directly with `include("src/TitanPCSAFT.jl")` followed by `using .TitanPCSAFT`.

## Inputs and outputs

All vectors follow the same component order. Supply mole fractions summing to one, a positive segment count `m`, segment diameter in angstrom, segment energy divided by Boltzmann's constant in K, and molar masses in g/mol. The interaction matrix is symmetric with zero diagonal. Its values are held constant during differentiation.

The public interfaces use K, Pa and mol/m³. The additional mass-density field uses kg/m³.

| Field | Meaning | Unit |
|---|---|---|
| `rho_mol_m3` | Molar density | mol/m³ |
| `rho_kg_m3` | Mass density | kg/m³ |
| `Z` | Full compressibility factor | dimensionless |
| `Ares_J_mol` | Residual Helmholtz energy | J/mol |
| `Hres_J_mol` | Residual enthalpy | J/mol |
| `Sres_J_mol_K` | Residual entropy at equal temperature and volume | J/(mol K) |
| `Sres_TP_J_mol_K` | Residual entropy at equal temperature and pressure | J/(mol K) |
| `lnphi` | Natural logarithms of fugacity coefficients | dimensionless |
| `P_Pa` | Calculated pressure | Pa |
| `y_vapor` | Equilibrium vapor mole fractions | dimensionless |
| `rho_liquid_mol_m3` | Equilibrium liquid molar density | mol/m³ |
| `rho_vapor_mol_m3` | Equilibrium vapor molar density | mol/m³ |

Successful calculations return `converged=true`. Invalid inputs and unsuccessful calculations raise exceptions. Fixed-density calculations retain signed EOS pressures so that subcritical isotherms can be examined.

## Scientific conventions

The implementation follows Gross and Sadowski (2001), Table 1 and Appendix A, with the like-pair contact function of A.7 and the reciprocal compressibility expression of A.11. It uses the Lorentz-Berthelot rules with the factor `(1-kij)` applied to the geometric mean energy.

The gas constant is `8.31446261815324 J/(mol K)`. Avogadro's constant is `6.02214076e23 mol⁻¹`. One angstrom is `1e-10 m`. Molecular number density in inverse cubic angstrom is molar density multiplied by Avogadro's constant and `1e-30`.

Writing `a = Ares/(RT)`, the implementation uses

    Z = 1 + rho * (da/drho)_T,x
    Hres/(RT) = Z - 1 - T * (da/dT)_rho,x
    Sres(T,V)/R = -a - T * (da/dT)_rho,x
    Sres(T,P)/R = Sres(T,V)/R + log(Z)

The required entropy field follows the equal-volume convention inferred from the supplied EgiChem values. Those values satisfy `T*Sres = Hres - Ares - RT*(Z-1)` within their displayed precision. The additional entropy field implements the pressure-reference conversion in A.47.

Pressure uses an analytic density derivative. Temperature and binary composition derivatives use complex-step differentiation of the Helmholtz expression. This includes the explicit composition derivative of the chain-contact term noted in the original Titan source.

The density solver locates turning points of the isotherm, then brackets roots on mechanically stable intervals up to the close-packing limit. Vapor and liquid select the lowest and highest available stable density roots, respectively. Both choices return the same density when there is only one root. The stable option compares the residual Gibbs energy of candidate roots at fixed composition. It does not perform a composition-splitting flash.

The bubble solver enforces equality of both component fugacities using logarithmic pressure and vapor composition coordinates. It checks phase separation, mechanical stability and local composition stability. Pure endpoints use a scalar saturation calculation. Very near criticality, distinct branches can become numerically indistinguishable and the solver can report failure.

Association, polar interactions, ideal-gas heat-capacity models and database lookup are outside the implemented model.

## Verification and provenance

Run `julia --project=. test/runtests.jl` from the project root. The tests include the 20 supplied public states, independent thermodynamic identities, pressure inversion, component-order symmetry, invalid inputs and vapor-liquid fugacity equality.

The model is based on J. Gross and G. Sadowski, *Industrial & Engineering Chemistry Research* 40 (2001), 1244–1260, DOI 10.1021/ie0003887, and Daniel Cordier's Titan PC-SAFT Fortran implementation. The Titan nitrogen and methane example follows the supplied database and Cordier et al. (2021), *Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers*.

## Submission note

`submission.toml` declares all three interfaces in `src/TitanPCSAFT.jl`. The source was reviewed by reasoning through the equations, unit conversions, reference conventions, derivative identities and solver branches. Compilation and test execution were unavailable during this tool-free submission. The included tests have therefore not been run.
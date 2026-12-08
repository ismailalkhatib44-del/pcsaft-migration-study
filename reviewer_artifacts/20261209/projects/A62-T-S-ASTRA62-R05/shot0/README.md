# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for pure fluids and binary mixtures. All component properties and binary interaction parameters are explicit inputs. No external database, package, executable, or thermodynamic service is needed.

The evaluator manifest is `submission.toml`. The module entry file is `src/TitanPCSAFT.jl`.

## Quick start

Start Julia from the project directory with `julia --project=.` and enter the following commands.

    using TitanPCSAFT

    x = [0.20, 0.80]
    m = [1.2414, 1.0000]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    M = [28.0134, 16.0425]
    K = [0.0 0.03; 0.03 0.0]

    liquid = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, M, K, "liquid")
    vapor = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, M, K, "vapor")

    p = evaluate_pressure(90.0, liquid.rho_mol_m3, x, m, sigma, epsilon, K)

    bubble = bubble_point(110.0, x, m, sigma, epsilon, M, K)
    println(bubble.P_Pa, " Pa")
    println(bubble.y_vapor)

A pure methane calculation uses length-one vectors and a 1-by-1 interaction matrix.

    methane = evaluate_state(298.15, 1.0e6, [1.0], [1.0], [3.7039],
                             [150.030], [16.0425], zeros(1, 1), "stable")

## Units and conventions

| Input | Meaning | Unit |
|---|---|---|
| `T_K` | Absolute temperature | K |
| `P_Pa` | Absolute pressure | Pa |
| `rho_mol_m3` | Molar density | mol/m³ |
| `x`, `x_liquid` | Normalized mole fractions | dimensionless |
| `m` | Segment numbers | dimensionless |
| `sigma_A` | Segment diameters | Å |
| `epsilon_K` | Segment energy divided by Boltzmann's constant | K |
| `molar_mass_g_mol` | Component molar masses | g/mol |
| `kij` | Symmetric interaction matrix with zero diagonal | dimensionless |

The gas constant is 8.31446261815324 J/(mol K). Avogadro's constant is 6.02214076 × 10²³ mol⁻¹. One cubic angstrom equals 10⁻³⁰ m³.

`evaluate_state` returns molar density, mass density in kg/m³, total compressibility factor `Z`, residual Helmholtz energy and enthalpy in J/mol, residual entropy in J/(mol K), natural logarithms of fugacity coefficients, and convergence status.

For reduced residual Helmholtz energy `a = Ares/(RT)`, the implemented definitions are

    Z = 1 + rho * (da/drho)_T,x
    Hres = RT * (Z - 1 - T * (da/dT)_rho,x)
    Sres = -R * (a + T * (da/dT)_rho,x)

`Sres_J_mol_K` uses the equal-temperature, equal-density ideal-gas reference consistent with the supplied public table. The additional `Sres_TP_J_mol_K` applies the equal-pressure correction `R*log(Z)` from Appendix A.47.

The fugacity of component `i` is `x[i] * P_Pa * exp(lnphi[i])`. Zero mole fractions are supported through limiting residual chemical potentials.

`evaluate_pressure` evaluates the specified density directly, including signed pressures on the mathematical continuation of the isotherm. It does not perform phase selection.

## Numerical method

The model follows Gross and Sadowski (2001), Table 1 and Appendix A, and the working non-associating equations in Daniel Cordier's Titan Fortran implementation.

The hard-sphere expressions use ratios of mixture moments to remove zero-density singularities. The contact function follows Appendix A.7. The dispersion compressibility correction uses the reciprocal in A.11. The complete hard-chain free energy is differentiated, including the explicit composition dependence of its chain-link term.

A private second-order differentiation type evaluates density, temperature, and binary composition derivatives of the same Helmholtz expression. This keeps pressure, caloric properties, and fugacities thermodynamically consistent. Temperature derivatives hold molar density, composition, and the supplied interaction parameters fixed.

The density solver locates pressure turning points, brackets mechanically stable roots, and uses safeguarded Newton iteration. `"vapor"` selects the least dense root and `"liquid"` selects the densest root. Both select the sole root when only one exists. `"stable"` minimizes homogeneous Gibbs energy among the roots at the specified composition. This selection does not perform a multiphase flash.

The bubble solver uses damped Newton iteration in logarithmic liquid density, vapor density, and relative volatility. It checks pressure equality, component chemical-potential equality, distinct densities, local stability, and the vapor branch. The solver can report failure near critical coalescence or when no distinct solution is found. It does not determine global stability against additional liquid phases.

Invalid inputs raise descriptive exceptions. The physical packing-fraction limit is π/(3√2). Successful calculations return `converged=true`. Unsuccessful root or equilibrium calculations raise errors.

## Validation

Run `julia --project=. test/runtests.jl` from the project directory.

The tests include all 20 supplied public homogeneous states, pressure round trips, independent finite-difference checks of Helmholtz derivatives, component-order invariance, the dilute limit, Titan liquid and vapor roots, binary fugacity equality, and invalid inputs.

The public reference numbers appear exclusively in the tests. Production calculations depend only on the explicit inputs and universal PC-SAFT coefficients.

The submission received a reasoning-based review of the equations, units, derivative propagation, phase selection, equilibrium residuals, and manifest interfaces. Compilation and numerical execution were unavailable during the one-shot preparation, so the included tests remain unexecuted.

## Scientific sources

- Gross, J. and Sadowski, G. (2001). *Perturbed-Chain SAFT*. Industrial & Engineering Chemistry Research 40, 1244–1260. DOI 10.1021/ie0003887.
- Cordier, D. *PC-SAFT-Titan*, Fortran 2008 implementation supplied with this project assignment. Archived under DOI 10.5281/zenodo.5085305.
- Cordier, D. et al. (2021). *Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers*. Supplied manuscript, arXiv 2107.06348.
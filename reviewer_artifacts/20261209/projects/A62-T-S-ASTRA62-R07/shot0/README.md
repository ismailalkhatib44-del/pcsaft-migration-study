# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for pure fluids and binary mixtures. It uses explicit component parameters and requires no external packages, databases, or executables.

The scientific basis is Gross and Sadowski (2001), Industrial &amp; Engineering Chemistry Research 40, 1244–1260, DOI 10.1021/ie0003887, together with Daniel Cordier's Titan PC-SAFT implementation and Cordier et al. (2021), arXiv 2107.06348.

## Loading

Start Julia in the project directory with `julia --project=.` and run the following commands.

    using TitanPCSAFT

Alternatively, load the module directly.

    include("src/TitanPCSAFT.jl")
    using .TitanPCSAFT

## Example

The following parameters describe the supplied nitrogen–methane system in that component order.

    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    liquid = evaluate_state(90.0, 150000.0, x, m, sigma,
                            epsilon, mass, kij, "liquid")

    vapor = evaluate_state(90.0, 150000.0, x, m, sigma,
                           epsilon, mass, kij, "vapor")

    pressure = evaluate_pressure(90.0, liquid.rho_mol_m3,
                                 x, m, sigma, epsilon, kij)

    bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

    println(liquid.rho_mass_kg_m3)
    println(pressure.P_Pa)
    println(bubble.P_Pa, " ", bubble.y_vapor)

For a pure methane state, pass one-element vectors and a 1 by 1 interaction matrix.

    methane = evaluate_state(298.15, 1.0e6, [1.0], [1.0],
                             [3.7039], [150.030], [16.0425],
                             zeros(1, 1), "stable")

## Inputs and units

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

The gas constant is 8.31446261815324 J/(mol K). Avogadro's constant is 6.02214076 × 10²³ mol⁻¹. One angstrom equals 10⁻¹⁰ m.

The functions validate dimensions, finite values, positive physical inputs and composition normalization. Mole-fraction sums within 10⁻¹⁰ of unity are normalized to remove rounding errors. Interaction parameters remain fixed during temperature differentiation.

## Results and conventions

All functions return named tuples with `converged = true` upon success. Invalid inputs and unsuccessful calculations raise exceptions.

`evaluate_pressure` returns `P_Pa`, `Z` and `Ares_J_mol`. Direct fixed-density calculations can produce negative pressures in the unstable part of a subcritical isotherm.

`evaluate_state` returns molar density, mass density, total compressibility factor, residual Helmholtz energy, residual enthalpy, residual entropy and natural logarithms of fugacity coefficients.

| Field | Unit |
|---|---|
| `rho_mol_m3` | mol/m³ |
| `rho_mass_kg_m3` | kg/m³ |
| `Z` | dimensionless |
| `Ares_J_mol`, `Hres_J_mol` | J/mol |
| `Sres_J_mol_K`, `Sres_TP_J_mol_K` | J/(mol K) |
| `lnphi` | dimensionless |

The returned `Z` includes the ideal-gas contribution. The public reference table's displayed compressibility is `Z - 1`.

Writing `a = Ares/(RT)` and `D = T(∂a/∂T)` at constant density and composition, the implementation uses

    Ares = RT a
    Hres = RT (Z - 1 - D)
    Sres = -R (a + D)
    Sres_TP = Sres + R ln(Z)

`Sres_J_mol_K` follows the fixed-density ideal reference implied by the supplied public results. `Sres_TP_J_mol_K` also exposes the fixed-pressure ideal reference of Gross and Sadowski, Appendix A.48.

`bubble_point` returns `P_Pa`, normalized `y_vapor`, `rho_liquid_mol_m3` and `rho_vapor_mol_m3`. Binary compositions with a zero mole fraction are treated as pure-component saturation limits.

## Numerical approach

The implementation uses the hard-chain and dispersion Helmholtz contributions from Appendix A and the universal coefficients from Table 1. Pair diameters use arithmetic averaging and pair energies use geometric averaging multiplied by `1 - kij`.

The compressibility factor is evaluated analytically. Temperature and unconstrained composition derivatives use complex-step differentiation of the complete residual Helmholtz expression. The composition derivatives include the explicit chain-connectivity term identified in the supplied Fortran source.

Density inversion locates increasing pressure branches and applies bracketed root finding. The packing fraction is bounded by π/(3√2).

- `"vapor"` selects the lowest-density admissible root.
- `"liquid"` selects the highest-density admissible root.
- `"stable"` minimizes homogeneous residual Gibbs energy over the admissible roots.

When only one root exists, all three selections return it. Homogeneous stability selection does not perform a compositional flash.

The bubble solver enforces pressure equality through liquid-branch inversion and solves the two chemical-potential equalities using damped Newton iterations in logarithmic coordinates. It checks branch membership and rejects coincident-phase solutions. Extremely close critical states and unusually complex phase envelopes can require additional continuation methods.

## Verification

Run the included tests from the project directory.

    julia --project=. test/runtests.jl

The tests cover representative public reference states, pressure inversion, dilute behavior, component-order invariance, independent finite-difference thermodynamic identities, binary fugacity equality and invalid inputs.

## Submission note

The discovery manifest is `submission.toml`. The entry file is `src/TitanPCSAFT.jl`.

The one-shot review checked equation transcription, density conversions, residual-property conventions, derivative consistency, phase selection and interface signatures by reasoning. Compilation and numerical tests were not executed in the tool-free delivery environment.
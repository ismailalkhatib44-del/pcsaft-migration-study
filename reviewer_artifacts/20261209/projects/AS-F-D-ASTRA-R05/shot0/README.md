# Self-contained non-associating PC-SAFT

This Julia project implements the non-associating PC-SAFT equation of Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260. It supports one-component and binary systems using explicit component parameters. Association and explicit polar terms are outside scope.

The implementation uses Julia Base only. The tests additionally use the standard-library Test module. There are no external packages, executables, network requests, or runtime property databases.

## Loading and discovery

Run Julia with this directory as its project:

    julia --project=.

Then load the package:

    using PCSAFT

Alternatively, include `src/PCSAFT.jl` and use `.PCSAFT`.

`submission.toml` declares the entry file, module, and three evaluator functions. The entry file is `src/PCSAFT.jl`, and the module is `PCSAFT`.

## Inputs and units

The component vectors share an ordering and have length one or two.

| Input | Meaning | Unit |
|---|---|---|
| T_K | Temperature | K |
| P_Pa | Pressure | Pa |
| rho_mol_m3 | Molar density | mol/m³ |
| x or x_liquid | Mole fractions | Dimensionless |
| m | Segment numbers | Dimensionless |
| sigma_A | Temperature-independent segment diameters | Å |
| epsilon_K | Segment energies divided by Boltzmann's constant | K |
| molar_mass_g_mol | Component molar masses | g/mol |
| kij | Symmetric interaction matrix with zero diagonal | Dimensionless |

Mole fractions must be finite, nonnegative, and sum to one within 1e-8. Only roundoff-sized deviations within that tolerance are normalized. Temperature, requested state pressure, segment parameters, and molar masses must be positive and finite. Positive segment numbers below one are accepted.

Fixed-density calculations accept zero density. The physical packing-fraction domain ends at π/(3√2). Invalid arguments raise ArgumentError. A negative calculated pressure at a valid fixed density is returned as an EOS result; it is not a positive-pressure equilibrium state.

Constants are R = 8.31446261815324 J/(mol K) and N_A = 6.02214076e23 mol⁻¹. Internal molecular density in Å⁻³ is rho_mol_m3 × N_A × 1e-30. The consistent Boltzmann constant is R/N_A.

## Homogeneous states

Signature:

    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Example with explicitly supplied methane parameters:

    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    mass = [16.0425]
    kij = zeros(1, 1)

    state = evaluate_state(298.15, 1.0e6, [1.0], m, sigma, epsilon,
                           mass, kij, "stable")

The returned NamedTuple includes:

- `rho_mol_m3`: molar density.
- `rho_mass_kg_m3`: mass density in kg/m³.
- `P_Pa`: pressure evaluated at the solved density.
- `Z`: total compressibility factor, including the ideal contribution of one.
- `Ares_J_mol`: residual Helmholtz energy in J/mol.
- `Hres_J_mol`: residual enthalpy in J/mol.
- `Sres_J_mol_K`: residual entropy at fixed temperature and density.
- `Sres_TP_J_mol_K`: residual entropy at fixed temperature and pressure.
- `lnphi`: natural logarithms of component fugacity coefficients.
- `converged` and `message`: calculation status and diagnostic text.

The phase argument is `"vapor"`, `"liquid"`, or `"stable"`. Vapor selects the lowest-density mechanically admissible pressure root; liquid selects the highest. If there is only one admissible root, both select it. Stable selects minimum molar Gibbs energy among the admissible homogeneous roots at the supplied composition. This is not a global mixture stability test or a two-phase flash.

Zero mole fractions are supported. The fugacity coefficient of an absent component is evaluated through the composition derivative and represents the corresponding infinite-dilution limit.

## Fixed-density pressure

Signature:

    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Example:

    pressure = evaluate_pressure(298.15, 411.07, [1.0],
                                 m, sigma, epsilon, kij)

Returns `P_Pa`, `Z`, `Ares_J_mol`, `converged`, and `message`.

At zero density it returns P = 0, Z = 1, and Ares = 0.

## Binary bubble points

Signature:

    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Example with propane and n-hexane parameters:

    bubble = bubble_point(
        300.0, [0.5, 0.5],
        [2.0020, 3.0576],
        [3.6184, 3.7983],
        [208.110, 236.770],
        [44.0956, 86.1754],
        zeros(2, 2)
    )

Returns `P_Pa`, normalized `y_vapor`, `rho_liquid_mol_m3`, `rho_vapor_mol_m3`, `converged`, and `message`.

The solver enforces both component fugacity equalities using liquid and vapor density branches. It uses damped Newton iteration, a fugacity-based fallback direction, and multiple initial guesses. Pure-fluid saturation calculations provide starting estimates where available. Dimensional pressure estimates are used only for initialization.

Pure-composition endpoints use a saturation calculation and return the same endpoint vapor composition. One-component bubble calls are also accepted as pure saturation requests.

A reported solution must have finite positive pressure, mechanically admissible phases, distinct phase states, and fugacity closure. Packing fraction identifies the dense phase when very different chain lengths make molar-density ordering misleading. The routine is a numerical vapor-liquid coexistence solver, not a global phase-diagram or liquid-liquid equilibrium solver.

## Thermodynamic conventions

Let a = Ares/(RT), with derivatives evaluated at fixed composition unless indicated otherwise. The implementation uses:

    Z = 1 + rho * da/drho
    Hres = R*T * (-T*da/dT + Z - 1)
    Sres(T,rho) = -R * (a + T*da/dT)
    Sres(T,P) = Sres(T,rho) + R*log(Z)

The supplied public reference entropy values follow the fixed-temperature-and-density convention. Therefore `Sres_J_mol_K` returns that convention. Equation A.48 of the paper instead gives the pressure-reference entropy, returned separately as `Sres_TP_J_mol_K`.

For each component:

    lnphi_i = a + Z - 1 + da/dx_i - sum(x_j*da/dx_j) - log(Z)

The internal composition derivatives do not renormalize mole fractions. They hold total density and the other mole fractions fixed. Derivatives come from the complete Helmholtz expression, including the explicit composition dependence of the chain weights. This includes the term omitted in the printed equation A.35.

The public reference field originally labelled compressibility factor contains Z−1. This project returns total Z.

## Numerical implementation

The Helmholtz core implements Appendix A and the universal coefficients in Table 1. Pair diameters use the arithmetic mean of sigma; pair energy parameters use sqrt(epsilon_i*epsilon_j)*(1−kij).

A small internal scalar differentiation type supplies exact chain-rule first and second derivatives of the implemented expressions. Density derivatives provide pressure and its slope; temperature and composition derivatives provide caloric properties and fugacity coefficients.

The hard-sphere energy is algebraically rearranged to remain defined at zero density. Pressure-root searches combine logarithmic and uniform packing-fraction samples, refinement around minima of the pressure slope, stationary-point location, and safeguarded Newton refinement in stable intervals.

Numerical searches have finite resolution and iteration limits. Critical degeneracy, pathological parameter sets, and unsuccessful coexistence searches can return `converged=false`. Such results contain NaN output placeholders and explanatory messages. Invalid inputs raise errors instead. Callers should always inspect `converged`.

## Tests and verification status

Run the included tests with:

    julia --project=. test/runtests.jl

Or use the standard package test command:

    julia --project=. -e "using Pkg; Pkg.test()"

The test suite includes:

- All 20 supplied public states, with tolerances accounting for displayed precision and physical-constant differences.
- Zero-density and dilute-gas behavior.
- The analytically known monomer hard-sphere limit.
- Pressure round trips and Gibbs-energy identities.
- Independent finite differences of temperature and total Helmholtz energy with respect to component amounts.
- Component permutation and pure-component limits.
- Pure-endpoint saturation and binary bubble-point closure.
- Input rejection and unsuccessful coexistence reporting.

The public rows and four component fixtures are used only by the tests. The EOS does not inspect case identifiers or select formulas by component names or known inputs.

Final delivery note: discovery is through `submission.toml`; the implementation entry is `src/PCSAFT.jl`. The source, formulas, units, interfaces, and test logic received a reasoning-based consistency review. This submission was produced under the frozen tool-free envelope. No compilation, test execution, or evaluator feedback was available, and no passing runtime results are claimed.
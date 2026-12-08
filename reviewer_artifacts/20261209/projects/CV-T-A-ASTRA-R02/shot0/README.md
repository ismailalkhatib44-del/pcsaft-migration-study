# TitanPCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for pure fluids and binary mixtures. Julia 1.9 or newer is required. There are no external package dependencies, database lookups, foreign libraries, or name-based parameter selections.

From the project directory, run `julia --project=. examples/titan.jl`. Run the supplied tests with `julia --project=. test/runtests.jl`.

The interoperability manifest is `submission.toml`; its entry file is `src/TitanPCSAFT.jl`. Loading with either `using TitanPCSAFT` under the project or `include("src/TitanPCSAFT.jl"); using .TitanPCSAFT` is supported.

## Inputs and calls

All component vectors share the same ordering. Inputs use kelvin, pascal, and mol/m³. Segment diameters use angstrom; epsilon/k uses kelvin; molar masses use g/mol as required by the interface.

For the N2/CH4 example, define:

    using TitanPCSAFT
    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

Then call:

    s = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon, mass, kij, "liquid")
    p = evaluate_pressure(90.0, s.rho_mol_m3, x, m, sigma, epsilon, kij)
    b = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

Results are named tuples. Fugacity coefficients are available as `exp.(s.lnphi)`. Mass densities use kg/m³, energies use J/mol, and entropies and heat capacities use J/(mol K). `Cvres_J_mol_K` is only the residual contribution; total heat capacities require an independently supplied ideal-gas model.

The composition must be nonnegative and sum to one within 1e-8. Accepted roundoff is normalized on a copy. The interaction matrix must be finite, symmetric, and have a zero diagonal. Parameters and positive-temperature/pressure requirements are validated. Invalid inputs throw descriptive exceptions.

## Thermodynamic conventions

The energy kernel implements Gross and Sadowski (2001), Appendix A, using the Table 1 universal coefficients. The temperature-dependent segment diameter, hard-chain reference, dispersion terms, and Lorentz–Berthelot mixing rules are included. Association and polar contributions are outside scope. The supplied kij matrix is temperature independent.

Constants are R = 8.31446261815324 J/(mol K) and Avogadro's constant N_A = 6.02214076e23 mol⁻¹. One angstrom is 1e-10 m. Thus molecular number density in angstrom⁻³ is molar density multiplied by N_A × 1e-30.

Writing alpha = Ares/(RT), the implementation uses:

- Z = 1 + rho × alpha_rho.
- Hres/(RT) = -T × alpha_T + Z - 1, with differentiation at fixed density and composition.
- Sres(T,rho)/R = -alpha - T × alpha_T.
- Sres(T,P)/R = Sres(T,rho)/R + log(Z).
- Gres/(RT) = alpha + Z - 1 - log(Z).

`Sres_J_mol_K` returns the fixed-volume residual entropy, matching the supplied public numerical table. `Sres_PT_J_mol_K` returns the same-pressure entropy departure from Appendix A.48. The distinction matters for comparing caloric references.

Fugacity follows Appendix A.32–A.33. Composition differentiation is unconstrained internally, followed by the composition-weighted subtraction in the chemical potential. Differentiating the complete hard-chain energy includes the direct chain-composition term missing from printed equation A.35.

Pressure, caloric derivatives, and composition derivatives use a small internal second-order forward differentiation type. The dilute hard-sphere expression is algebraically rearranged to avoid division by zero; `log1p` preserves accuracy near zero density.

## Phase calculations

Density solving locates spinodals on a combined logarithmic and linear packing-fraction mesh and solves pressure on the resulting increasing branches with safeguarded Newton iteration. The packing domain is 0 ≤ eta ≤ 0.74048.

`"vapor"` selects the lowest mechanically stable density root; `"liquid"` selects the highest. `"stable"` selects the minimum Gibbs energy among homogeneous roots at the specified composition. This is homogeneous root selection, not a multicomponent flash or global phase-stability analysis.

The binary bubble solver enforces both component fugacity equalities using logarithmic pressure and a vapor-composition log ratio. Density branches are solved at each trial. Damping, multiple EOS-derived initial guesses, and an explicit density-gap check help avoid the trivial single-phase solution. Pure fluids and binary endpoints use a saturation-pressure bracket.

Unsuccessful bubble searches return `converged=false`, NaN thermodynamic outputs, and a reason. A state without an admissible density root raises an error. Fixed-density pressure evaluation can intentionally describe negative-pressure or unstable portions of an isotherm. Very close critical roots or unusually narrow branches can require a finer spinodal mesh; no global convergence guarantee is claimed.

## Migration and review

The scientific kernel replaces duplicated Fortran density/packing-fraction implementations and mutable database state with explicit parameters and shared functions. It retains the implemented non-associating model, including the documented equation corrections. It corrects the legacy enthalpy differentiation path and uses composition-weighted molar mass. Unfinished association code, console formatting, empirical solid heat capacities, and fitted ideal-gas acoustic adjustments are not part of this interface.

The provided self-tests cover all 20 public homogeneous states, six fugacity references, nine binary bubble references, pressure round trips, thermodynamic derivative identities, component-order invariance, the vacuum limit, distinct phase roots, and invalid input handling. Reference values occur only in tests.

This submission received reasoning-based review of equations, units, derivative rules, composition handling, phase selection, convergence checks, and Julia source organization. No Julia interpreter, compilation, or numerical tests were run during the tool-free attempt; the included tests are executable validation, not reported passing results.